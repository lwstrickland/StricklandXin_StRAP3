#!/usr/bin/env python3
"""
Collapse identical sequences *within each species* in a codon alignment.

Usage examples
--------------
# species taken from a 2-column TSV (seq_id <tab> species)
python3 dedup_by_species.py -i aln.fasta -m species_map.tsv -o aln.dedup.fasta

# species parsed from the header with a regex (first capture group = species)
#   e.g. headers like  potato_DMv6.1__Soltu.DM.11G025890  ->  species "potato_DMv6.1"
python3 dedup_by_species.py -i aln.fasta -r '^(.+?)__' -o aln.dedup.fasta

# keep only ONE sequence per species (the most common haplotype)
python3 dedup_by_species.py -i aln.fasta -m species_map.tsv -o aln.1perSp.fasta --one-per-species

Outputs
-------
<out>             deduplicated alignment (columns untouched, so still codon-aligned)
<out>.clusters.tsv  which sequences were collapsed into each kept representative
"""
import argparse
import re
import sys
from collections import OrderedDict


def read_fasta(path):
    seqs = OrderedDict()
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in seqs:
                    sys.exit(f"Duplicate sequence ID: {name}")
                seqs[name] = []
            else:
                seqs[name].append(line)
    return OrderedDict((k, "".join(v).upper()) for k, v in seqs.items())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True, help="aligned FASTA")
    ap.add_argument("-o", "--output", required=True, help="output aligned FASTA")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("-m", "--map", help="TSV: seq_id<TAB>species")
    g.add_argument("-r", "--regex", help="regex on seq ID; capture group 1 = species")
    ap.add_argument("--one-per-species", action="store_true",
                    help="keep a single representative per species (most frequent haplotype)")
    a = ap.parse_args()

    seqs = read_fasta(a.input)
    lengths = {len(s) for s in seqs.values()}
    if len(lengths) != 1:
        sys.exit(f"Sequences differ in length {sorted(lengths)} - is this an alignment?")

    # assign species
    if a.map:
        sp_of = {}
        with open(a.map) as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    sid, sp = line.rstrip("\n").split("\t")[:2]
                    sp_of[sid] = sp
        missing = [s for s in seqs if s not in sp_of]
        if missing:
            sys.exit(f"{len(missing)} IDs not in map, e.g. {missing[:5]}")
    else:
        pat = re.compile(a.regex)
        sp_of = {}
        for sid in seqs:
            m = pat.search(sid)
            if not m:
                sys.exit(f"Regex did not match ID: {sid}")
            sp_of[sid] = m.group(1)

    # group: species -> {sequence string -> [ids]}  (insertion order preserved)
    groups = OrderedDict()
    for sid, s in seqs.items():
        groups.setdefault(sp_of[sid], OrderedDict()).setdefault(s, []).append(sid)

    kept, rows = [], []
    for sp, haps in groups.items():
        hap_list = list(haps.items())
        if a.one_per_species:
            # most common haplotype wins; ties -> first seen
            hap_list = [max(hap_list, key=lambda kv: len(kv[1]))]
            all_ids = [i for ids in haps.values() for i in ids]
            rep = hap_list[0][1][0]
            kept.append(rep)
            rows.append((sp, rep, len(all_ids), len(haps), ",".join(all_ids)))
        else:
            for s, ids in hap_list:
                kept.append(ids[0])
                rows.append((sp, ids[0], len(ids), 1, ",".join(ids)))

    with open(a.output, "w") as out:
        for sid in kept:
            s = seqs[sid]
            out.write(f">{sid}\n")
            for i in range(0, len(s), 60):
                out.write(s[i:i + 60] + "\n")

    with open(a.output + ".clusters.tsv", "w") as out:
        out.write("species\trepresentative\tn_seqs_collapsed\tn_distinct_haplotypes\tmember_ids\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")

    print(f"{len(seqs)} input sequences, {len(groups)} species -> {len(kept)} kept", file=sys.stderr)


if __name__ == "__main__":
    main()
