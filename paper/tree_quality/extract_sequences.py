#!/usr/bin/env python3
"""Pull the sequences every subset needs out of the pool, in one pass.

All subsets together name far fewer sequences than the pool holds (the draws are nested, so the union is
roughly the largest subset), and they are aligned once and sliced per subset. So this reads the pool once
and writes the union as a single FASTA.

Reports any id that the pool does not hold: with subset-index --pool-ids there should be none, and if there
are, the subsets naming them are listed rather than silently coming out short.
"""

import argparse
import csv
import glob
import io
import os
import subprocess
import sys
from collections import defaultdict


def opener(path):
    if path.endswith(".zst"):
        p = subprocess.Popen(["zstdcat", path], stdout=subprocess.PIPE)
        return io.TextIOWrapper(p.stdout, errors="replace")
    if path.endswith(".gz"):
        import gzip
        return gzip.open(path, "rt", errors="replace")
    return open(path, errors="replace")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--subsets", required=True, help="directory of subset_*.tsv")
    p.add_argument("--pool", required=True)
    p.add_argument("--out", required=True, help="FASTA of the union")
    p.add_argument("--report", required=True)
    args = p.parse_args()

    wanted = defaultdict(set)           # id -> the subsets that ask for it
    for path in sorted(glob.glob(os.path.join(args.subsets, "subset_*.tsv"))):
        name = os.path.basename(path)[len("subset_"):-len(".tsv")]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                wanted[row["id"]].add(name)
    if not wanted:
        sys.exit(f"no subset_*.tsv in {args.subsets}: run subset-select first")
    print(f"sequences to extract: {len(wanted):,} (named by {len(set().union(*wanted.values()))} subsets)",
          file=sys.stderr)

    found = set()
    written = 0
    with opener(args.pool) as fh, open(args.out, "w") as out:
        keep = False
        for line in fh:
            if line.startswith(">"):
                ident = line[1:].strip().split()[0]
                keep = ident in wanted and ident not in found
                if keep:
                    found.add(ident)
                    written += 1
                    out.write(f">{ident}\n")
            elif keep:
                out.write(line if line.endswith("\n") else line + "\n")

    missing = sorted(set(wanted) - found)
    with open(args.report, "w") as rep:
        rep.write(f"requested\t{len(wanted)}\nwritten\t{written}\nmissing\t{len(missing)}\n")
        if missing:
            rep.write("\nmissing ids (the subsets that name them)\n")
            for ident in missing[:200]:
                rep.write(f"  {ident}\t{','.join(sorted(wanted[ident]))}\n")
            if len(missing) > 200:
                rep.write(f"  ... and {len(missing) - 200} more\n")

    print(open(args.report).read())
    if missing:
        sys.exit(f"{len(missing)} of {len(wanted)} ids are not in the pool; see {args.report}")


if __name__ == "__main__":
    main()
