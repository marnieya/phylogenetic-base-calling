#!/usr/bin/env python3
"""Turn one subset's alignment into the files tronko-build reads: an MSA, and a taxonomy over the same names.

Three things happen here, each for a reason:

* **Duplicates are collapsed.** SARS-CoV-2 subsets contain identical genomes. RAxML-NG drops duplicate
  sequences and builds a tree without them, which would leave the tree, the MSA and the taxonomy disagreeing
  about which names exist - and tronko-build requires them to agree. Collapsing first also keeps FastTree and
  RAxML-NG on exactly the same input, which is what makes the R2.3 comparison a comparison. The count that
  survives is reported: a subset of N sequences is a database of fewer unique haplotypes, and both numbers
  belong in the cost table.
* **Names are sanitised.** Pool ids carry characters that Newick and the tree builders treat as syntax. Each
  sequence gets a label of [A-Za-z0-9._-] only, with labels.tsv recording what it was.
* **A taxonomy is written.** tronko-build wants seven ranks. Only the last two carry information here -
  Nextstrain clade, then Pango lineage with the label - and the first five are fixed strings. This is a
  synthetic taxonomy for a single-species tree, not a claim about virus taxonomy.

The reference genome is kept whatever happens: it is the outgroup the tree is rooted on.

Tables are written with Unix line endings, not csv's CRLF default: awk, cut and sort read these too, and a
trailing carriage return silently breaks the last column for them.
"""

import argparse
import csv
import os
import re
import sys

FIXED_RANKS = ["Viruses", "Riboviria", "Nidovirales", "Coronaviridae", "Betacoronavirus"]


def writer(fh):
    return csv.writer(fh, delimiter="\t", lineterminator="\n")


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].strip().split()[0], []
            elif name is not None:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def sanitize(name, taken):
    label = re.sub(r"[^A-Za-z0-9._-]", "_", name)
    if label in taken:
        i = 2
        while f"{label}_{i}" in taken:
            i += 1
        label = f"{label}_{i}"
    taken.add(label)
    return label


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--alignment", required=True, help="one subset alignment from subset-slice")
    p.add_argument("--subset", help="the subset tsv, for lineage and clade")
    p.add_argument("--reference", required=True, help="the reference FASTA, for the outgroup's name")
    p.add_argument("--out", required=True, help="directory for msa.fasta, taxonomy.txt, labels.tsv")
    p.add_argument("--keep-duplicates", action="store_true",
                   help="do not collapse identical sequences (RAxML-NG will drop them anyway)")
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    ref_name = next(read_fasta(args.reference))[0]

    meta = {}
    if args.subset and os.path.exists(args.subset):
        with open(args.subset, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
                meta[row["id"]] = row

    records = list(read_fasta(args.alignment))
    if not records:
        sys.exit(f"no sequences in {args.alignment}")
    widths = {len(seq) for _, seq in records}
    if len(widths) != 1:
        sys.exit(f"{args.alignment} is not an alignment: widths {sorted(widths)}")
    if ref_name not in {name for name, _ in records}:
        sys.exit(f"the reference {ref_name!r} is not in {args.alignment}: nothing to root the tree on")

    # Collapse identical sequences, preferring the reference as the representative so it always survives.
    kept, duplicates = [], []
    if args.keep_duplicates:
        kept = records
    else:
        first_with = {}
        for name, seq in records:
            key = seq.upper()
            if key in first_with and name != ref_name:
                duplicates.append((name, first_with[key]))
                continue
            if key in first_with and name == ref_name:
                earlier = first_with[key]
                kept = [(n, s) for n, s in kept if n != earlier]
                duplicates.append((earlier, ref_name))
            first_with[key] = name
            kept.append((name, seq))

    taken = set()
    labels = []
    with open(os.path.join(args.out, "msa.fasta"), "w") as msa:
        for name, seq in sorted(kept, key=lambda r: (r[0] != ref_name,)):   # reference first
            label = sanitize(name, taken)
            labels.append((label, name))
            msa.write(f">{label}\n{seq}\n")

    with open(os.path.join(args.out, "labels.tsv"), "w", newline="") as fh:
        w = writer(fh)
        w.writerow(["label", "id", "is_reference"])
        for label, name in labels:
            w.writerow([label, name, "yes" if name == ref_name else "no"])

    with open(os.path.join(args.out, "taxonomy.txt"), "w") as tax:
        for label, name in labels:
            if name == ref_name:
                clade, lineage = "19A", "Wuhan-Hu-1"
            else:
                row = meta.get(name, {})
                clade = re.sub(r"[^A-Za-z0-9._-]", "_", (row.get("clade") or "unknown"))
                lineage = re.sub(r"[^A-Za-z0-9._-]", "_", (row.get("lineage") or "unknown"))
            ranks = FIXED_RANKS + [clade, f"{lineage}_{label}"]
            tax.write(f"{label}\t{';'.join(ranks)}\n")

    with open(os.path.join(args.out, "duplicates.tsv"), "w", newline="") as fh:
        w = writer(fh)
        w.writerow(["dropped_id", "represented_by"])
        w.writerows(duplicates)

    report = os.path.join(args.out, "prepare_report.txt")
    with open(report, "w") as rep:
        rep.write(f"alignment\t{args.alignment}\nreference\t{ref_name}\n")
        rep.write(f"columns\t{widths.pop()}\n")
        rep.write(f"sequences in\t{len(records)}\nunique sequences\t{len(labels)}\n")
        rep.write(f"duplicates collapsed\t{len(duplicates)}\n")
        rep.write(f"without lineage metadata\t{sum(1 for _, n in labels if n != ref_name and n not in meta)}\n")
    print(open(report).read())


if __name__ == "__main__":
    main()
