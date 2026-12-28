#!/usr/bin/env python3
"""Cut each subset's alignment out of the one alignment of the union.

Every subset gets the same columns, because they all come from the same reference-guided alignment, and
every subset gets the reference sequence first: it roots the tree and fixes the coordinate frame the priors
and the calls use.

Writes <out>/aln_<subset>.fasta and <out>/slices_summary.tsv (subset, sequences asked for, written, columns).
"""

import argparse
import csv
import glob
import os
import sys


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].strip().split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--alignment", required=True, help="the aligned union")
    p.add_argument("--subsets", required=True, help="directory of subset_*.tsv")
    p.add_argument("--reference", required=True, help="FASTA of the reference, as aligned")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    aln = dict(read_fasta(args.alignment))
    if not aln:
        sys.exit(f"no sequences in {args.alignment}")
    widths = {len(s) for s in aln.values()}
    if len(widths) != 1:
        sys.exit(f"the alignment is ragged: column counts {sorted(widths)}")
    width = widths.pop()

    ref_name = next(iter(read_fasta(args.reference)))[0]
    if ref_name not in aln:
        sys.exit(f"the reference {ref_name} is not in the alignment: "
                 "align the union against it with --keeplength --addfragments")
    ref_len = len(next(iter(read_fasta(args.reference)))[1])
    if width != ref_len:
        print(f"WARNING: {width} columns, reference is {ref_len} bases: "
              "the alignment did not keep the reference's coordinates", file=sys.stderr)

    rows = []
    for path in sorted(glob.glob(os.path.join(args.subsets, "subset_*.tsv"))):
        name = os.path.basename(path)[len("subset_"):-len(".tsv")]
        with open(path, newline="") as fh:
            ids = [r["id"] for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)]
        out_path = os.path.join(args.out, f"aln_{name}.fasta")
        written, missing = 0, []
        with open(out_path, "w") as out:
            out.write(f">{ref_name}\n{aln[ref_name]}\n")
            for ident in ids:
                if ident == ref_name:
                    continue
                seq = aln.get(ident)
                if seq is None:
                    missing.append(ident)
                    continue
                out.write(f">{ident}\n{seq}\n")
                written += 1
        rows.append([name, len(ids), written + 1, width, len(missing)])
        if missing:
            print(f"WARNING: {name}: {len(missing)} ids not in the alignment", file=sys.stderr)

    with open(os.path.join(args.out, "slices_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["subset", "ids_requested", "sequences_written_incl_reference", "columns", "missing"])
        w.writerows(rows)
    print(f"wrote {len(rows)} subset alignments to {args.out}")


if __name__ == "__main__":
    main()
