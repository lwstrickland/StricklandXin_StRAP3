#!/usr/bin/env python3
"""
Pull CDS sequences for a list of gene IDs out of many per-accession CDS FASTA files
and write them to one FASTA -- as nucleotide CDSs, as translated proteins, or both --
plus a log of what was (and wasn't) found.

Input: a tab-separated table with three columns (a header row is optional):
    accession   cds_path                                                         gene_id
    DMv6.1      /path/to/DM_1-3_516_R44_potato.v6.1.working_models.cds.fa.gz     Soltu.DM.11G025890
    Phygri1_3   /path/to/Phygri1_3.cds.fa                                        mRNA:Phygri_11g005740.1
    ...
One row per gene; an accession can appear on many rows (e.g., 4 alleles in a tetraploid).
Column 2 always points at CDS FASTAs (plain or gzipped).

Usage (-t/--type is required):
    python ExtractSeqs_11.01.2026.py genes.tsv -t transcript -o out/StRAP3_CDS.fa
    python ExtractSeqs_11.01.2026.py genes.tsv -t protein    -o out/StRAP3_prot.fa
    python ExtractSeqs_11.01.2026.py genes.tsv -t both       -o out/StRAP3_CDS.fa
        # -> out/StRAP3_CDS.fa (CDS) and out/StRAP3_CDS.protein.fa (proteins)
    ... --longest          # one isoform per gene (chosen by CDS length)
    ... --with-accession   # >accession__gene_id
    ... --safe-names       # ':' etc. -> '_'
    ... --keep-stops       # proteins: keep '*' for stop codons instead of cleaning them

--type:
  transcript  write the extracted CDSs unchanged.
  protein     translate each extracted CDS (standard genetic code, from the first base,
              which is where a CDS starts) and write the proteins. Headers are exactly
              the ones the CDSs would get, so CDS and protein files pair up 1:1.
  both        write both files with identical headers (handy for PAL2NAL-style
              codon alignments).

Translation details: codons containing N or other ambiguity codes become 'X'; an
incomplete final codon is dropped; a final stop codon is removed and internal stops
become 'X' (so the output works directly in DIAMOND/MAFFT), unless --keep-stops is
set, in which case every stop is written as '*'. The log's translation_notes column
flags no_ATG_start, length_not_multiple_of_3, internal_stops=N and no_stop_codon.
Several internal stops usually mean the FASTA holds mRNAs with UTRs rather than CDSs,
or a broken gene model; the script warns when this is common in a file.

Matching (tried from strictest to loosest; for each gene only the strictest level
that finds anything is used, so a looser rule never adds extra records):
  1. exact_id        the record ID (header text up to the first space) equals the gene ID.
  2. normalized_id   ignoring case and type prefixes such as "mRNA:", "transcript:",
                     "gene:", "cds-", "rna-", the gene ID equals either the record ID or
                     an ID-like attribute in the rest of the header
                     (gene=, gene_id=, transcript_id=, ID=, Parent=, name=, locus_tag=,
                     protein_id=; NCBI-style [gene=...] also works). Pieces of a
                     '|'-separated record ID are checked too, and a gene ID containing
                     '|' is also tried by its last piece (gnl|WGS:...|MSTRG.1 -> MSTRG.1).
  3. isoform_prefix  as in 2, but the record's ID starts with the gene ID followed by
                     '.', '-', '_' or 't' (a gene ID picks up its isoforms, e.g.
                     Soltu.DM.03G012340 -> Soltu.DM.03G012340.1, .2).

Output FASTA headers: the gene ID from column 3. If one gene yields several isoforms
(and --longest is not set), each gets its own record ID instead so names stay unique.
Any remaining duplicate names get _dup2, _dup3, ...

Log: <output name without .fa/.fasta/.fna>.log in the same directory as the output.
It is a TSV with one row per input gene (found / not_found / file_not_found, how it
matched, which records, lengths, translation notes), followed by '#' summary lines.

No dependencies beyond the Python standard library (no gffread/seqkit needed).
"""
import argparse, csv, gzip, os, re, sys
from collections import defaultdict

TYPE_PREFIX = re.compile(r"^(?:mrna|transcript|gene|cds|protein|rna|exon)[:\-]", re.I)
ATTR = re.compile(r"\[?([A-Za-z_]+)=([^\s\];]+)")
ID_KEYS = {"gene", "gene_id", "geneid", "transcript", "transcript_id", "id",
           "parent", "name", "locus", "locus_tag", "protein_id"}
SEPARATORS = ".-_t"
TIERS = {1: "exact_id", 2: "normalized_id", 3: "isoform_prefix"}
NUCLEOTIDES = set("ACGTUN")

# Standard genetic code (NCBI table 1), codons in TCAG order.
_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AAS[16 * i + 4 * j + k]
               for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)}


def open_any(path):
    """Open plain or gzipped text, deciding by the file's first bytes."""
    with open(path, "rb") as fh:
        is_gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if is_gz else open(path)


def read_fasta(path):
    """Yield (full header without '>', sequence)."""
    header, chunks = None, []
    with open_any(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:].strip(), []
            elif line:
                chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def translate(cds, keep_stops=False):
    """Translate a CDS from its first base. Returns (protein, [notes])."""
    s = cds.upper().replace("U", "T")
    notes = []
    if not s.startswith("ATG"):
        notes.append("no_ATG_start")
    if len(s) % 3:
        notes.append("length_not_multiple_of_3")
    aa = [CODON_TABLE.get(s[i:i + 3], "X") for i in range(0, len(s) - len(s) % 3, 3)]
    prot = "".join(aa)
    if prot.endswith("*"):
        body = prot[:-1]
    else:
        body = prot
        notes.append("no_stop_codon")
    n_internal = body.count("*")
    if n_internal:
        notes.append(f"internal_stops={n_internal}")
    if keep_stops:
        return prot, notes
    return body.replace("*", "X"), notes


def looks_like_nucleotide(seqs):
    """True if at least 90% of the letters are A, C, G, T, U or N."""
    letters = [c for s in seqs for c in s.upper() if c.isalpha()]
    return bool(letters) and sum(c in NUCLEOTIDES for c in letters) / len(letters) >= 0.9


def strip_prefix(s):
    """Remove type prefixes like 'mRNA:' or 'rna-' (repeatedly, e.g. 'transcript:mRNA:')."""
    s = s.strip()
    for _ in range(3):
        new = TYPE_PREFIX.sub("", s)
        if new == s:
            break
        s = new
    return s


def normalize(s):
    return strip_prefix(s).casefold()


def header_ids(header):
    """Return (record_id, [candidate IDs found in the header])."""
    parts = header.split(None, 1)
    record_id = parts[0] if parts else ""
    cands = [record_id] + [p for p in record_id.split("|") if p and p != record_id]
    if len(parts) > 1:
        cands += [v for k, v in ATTR.findall(parts[1]) if k.lower() in ID_KEYS]
    return record_id, cands


def read_table(path):
    """Read accession, cds_path, gene_id rows; a header row (first cell 'accession') is optional."""
    rows = []
    with open(path, newline="") as fh:
        for i, row in enumerate(csv.reader(fh, delimiter="\t")):
            if not row or all(not c.strip() for c in row):
                continue
            row = [c.strip() for c in row]
            if i == 0 and row[0].lower() == "accession":
                continue
            if len(row) < 3:
                sys.exit(f"Error: line {i + 1} of {path} has fewer than 3 tab-separated columns: {row}")
            rows.append(tuple(row[:3]))
    return rows


def out_root(out):
    """Output path without .gz and a FASTA extension (used for the log and protein file)."""
    base = out[:-3] if out.endswith(".gz") else out
    root, ext = os.path.splitext(base)
    return root if ext.lower() in {".fa", ".fasta", ".fna", ".ffn", ".faa", ".pep"} else base


def wrap(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table", help="TSV with columns: accession, cds_path, gene_id")
    ap.add_argument("-t", "--type", required=True, choices=["transcript", "protein", "both"],
                    help="output CDSs (transcript), translated proteins (protein), or both")
    ap.add_argument("-o", "--out", required=True,
                    help="output FASTA (with -t both: the CDS file; proteins go to <out>.protein.fa)")
    ap.add_argument("--keep-stops", action="store_true",
                    help="proteins: write stop codons as '*' instead of dropping the final one "
                         "and turning internal ones into 'X'")
    ap.add_argument("--longest", action="store_true",
                    help="keep only the longest isoform per gene (by CDS length)")
    ap.add_argument("--with-accession", action="store_true",
                    help="write headers as accession__gene_id instead of gene_id")
    ap.add_argument("--safe-names", action="store_true",
                    help="replace characters other than letters, digits, '.', '-', '_' in headers "
                         "with '_' (colons etc. break Newick trees)")
    args = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    root = out_root(args.out)
    log_path = root + ".log"
    write_cds = args.type in ("transcript", "both")
    write_prot = args.type in ("protein", "both")
    cds_out = args.out if write_cds else None
    prot_out = args.out if args.type == "protein" else (root + ".protein.fa" if write_prot else None)

    # Group genes by file so each FASTA is read once; drop exact duplicate rows.
    rows, seen_rows, n_dup_rows = [], set(), 0
    for r in read_table(args.table):
        if r in seen_rows:
            n_dup_rows += 1
            continue
        seen_rows.add(r)
        rows.append(r)
    by_file = defaultdict(list)  # cds_path -> [row index]
    for idx, (_, path, _) in enumerate(rows):
        by_file[path].append(idx)

    results = {}      # row index -> dict for the log
    used_names = defaultdict(int)
    n_written = 0
    n_flagged = 0
    warnings = []

    cds_fh = open(cds_out, "w") if cds_out else None
    prot_fh = open(prot_out, "w") if prot_out else None
    try:
        for path, idxs in by_file.items():
            if not os.path.isfile(path):
                for i in idxs:
                    results[i] = {"status": "file_not_found"}
                print(f"{path}: FILE NOT FOUND ({len(idxs)} genes skipped)", file=sys.stderr)
                continue

            raw_index, norm_index = defaultdict(list), defaultdict(list)
            for i in idxs:
                gid = rows[i][2]
                raw_index[gid].append(i)
                keys = {normalize(gid)}
                if "|" in gid:  # e.g. rna-gnl|WGS:JBJKTR|MSTRG.21145.1 -> also try MSTRG.21145.1
                    keys.add(normalize(gid.rsplit("|", 1)[1]))
                for k in keys:
                    norm_index[k].append(i)

            hits = defaultdict(lambda: defaultdict(list))  # row -> tier -> [(record_id, seq, via)]
            for header, seq in read_fasta(path):
                record_id, cands = header_ids(header)
                best = {}  # row -> (tier, via): strictest match for this record

                def note(i, tier, via):
                    if i not in best or tier < best[i][0]:
                        best[i] = (tier, via)

                for i in raw_index.get(record_id, ()):
                    note(i, 1, record_id)
                for cand in cands:
                    nc = normalize(cand)
                    for i in norm_index.get(nc, ()):
                        note(i, 2, cand)
                    for pos in range(1, len(nc)):
                        if nc[pos] in SEPARATORS:
                            for i in norm_index.get(nc[:pos], ()):
                                note(i, 3, cand)
                for i, (tier, via) in best.items():
                    hits[i][tier].append((record_id, seq, via))

            matched = [r[1] for tiers in hits.values() for recs in tiers.values() for r in recs]
            if matched and not looks_like_nucleotide(matched):
                warnings.append(f"{path}: matched sequences look like protein, not CDS -- "
                                f"column 2 should point at CDS FASTAs")

            n_found, n_recs_file, n_internal_file = 0, 0, 0
            for i in idxs:
                acc, _, gid = rows[i]
                if not hits.get(i):
                    results[i] = {"status": "not_found"}
                    continue
                n_found += 1
                tier = min(hits[i])
                recs = hits[i][tier]
                if args.longest and len(recs) > 1:
                    recs = [max(recs, key=lambda r: len(r[1]))]

                names, nt_lens, aa_lens, tnotes = [], [], [], []
                for record_id, seq, via in recs:
                    name = gid if len(recs) == 1 else strip_prefix(record_id)
                    if args.with_accession:
                        name = f"{acc}__{name}"
                    if args.safe_names:
                        name = re.sub(r"[^A-Za-z0-9._-]", "_", name)
                    used_names[name] += 1
                    if used_names[name] > 1:
                        name = f"{name}_dup{used_names[name]}"
                    names.append(name)
                    nt_lens.append(str(len(seq)))

                    if cds_fh:
                        cds_fh.write(f">{name}\n{wrap(seq)}\n")
                    if prot_fh:
                        prot, notes = translate(seq, args.keep_stops)
                        prot_fh.write(f">{name}\n{wrap(prot)}\n")
                        aa_lens.append(str(len(prot)))
                        tnotes.append(";".join(notes) or "ok")
                        n_recs_file += 1
                        if notes:
                            n_flagged += 1
                        if any(n.startswith("internal_stops") for n in notes):
                            n_internal_file += 1
                    n_written += 1

                results[i] = {
                    "status": "found",
                    "match_type": TIERS[tier],
                    "n_records": str(len(recs)),
                    "records": ",".join(r[0] for r in recs),
                    "matched_via": ",".join(sorted({r[2] for r in recs})),
                    "headers": ",".join(names),
                    "nt": ",".join(nt_lens),
                    "aa": ",".join(aa_lens) or "NA",
                    "tnotes": ",".join(tnotes) or "NA",
                }
            if n_recs_file and n_internal_file / n_recs_file > 0.2:
                warnings.append(f"{path}: {n_internal_file}/{n_recs_file} translated records have internal "
                                f"stops -- the file may hold mRNAs with UTRs rather than CDSs")
            print(f"{path}: {n_found}/{len(idxs)} genes found", file=sys.stderr)
    finally:
        for fh in (cds_fh, prot_fh):
            if fh:
                fh.close()

    # Log: one row per gene, then summary lines.
    cols = ["accession", "gene_id", "status", "match_type", "n_records", "matched_records",
            "matched_via", "output_headers", "lengths_nt", "lengths_aa", "translation_notes", "cds_path"]
    counts = defaultdict(int)
    tier_counts = defaultdict(int)
    with open(log_path, "w") as lg:
        lg.write("\t".join(cols) + "\n")
        for i, (acc, path, gid) in enumerate(rows):
            r = results[i]
            counts[r["status"]] += 1
            if r["status"] == "found":
                tier_counts[r["match_type"]] += 1
            lg.write("\t".join([acc, gid, r["status"], r.get("match_type", "NA"),
                                r.get("n_records", "0"), r.get("records", "NA"),
                                r.get("matched_via", "NA"), r.get("headers", "NA"),
                                r.get("nt", "NA"), r.get("aa", "NA"), r.get("tnotes", "NA"),
                                path]) + "\n")
        outputs = [f"CDS -> {cds_out}"] if cds_out else []
        if prot_out:
            outputs.append(f"proteins -> {prot_out} ("
                           + ("stops kept as '*'" if args.keep_stops else "final stop removed, internal stops -> X")
                           + ")")
        summary = [
            f"type: {args.type}",
            f"input rows: {len(rows) + n_dup_rows} ({n_dup_rows} exact duplicate rows skipped)",
            f"genes found: {counts['found']} "
            f"({', '.join(f'{k}: {v}' for k, v in sorted(tier_counts.items())) or 'none'})",
            f"genes not found: {counts['not_found']}",
            f"genes in missing files: {counts['file_not_found']}",
            f"records written: {n_written} per output file",
            *outputs,
        ]
        if prot_out:
            summary.append(f"translated records with notes (see translation_notes): {n_flagged}")
        not_found = [f"{rows[i][0]}\t{rows[i][2]}" for i in range(len(rows))
                     if results[i]["status"] != "found"]
        lg.write("\n# SUMMARY\n" + "".join(f"# {s}\n" for s in summary))
        if not_found:
            lg.write("# NOT FOUND (accession, gene_id):\n" + "".join(f"#   {s}\n" for s in not_found))
        if warnings:
            lg.write("# WARNINGS:\n" + "".join(f"#   {w}\n" for w in warnings))

    print("\n".join(summary) + f"\nlog: {log_path}", file=sys.stderr)
    for w in warnings:
        print(f"WARNING: {w}", file=sys.stderr)


if __name__ == "__main__":
    main()