#!/usr/bin/env python3
"""Choose the reference-era sequences our samples are compared against (R3.2).

The reviewers ask how far each sample is from the closest haplotype in the reference database, and the
database's own MSA is not in hand. The stand-in is every pool sequence collected before the database's
cutoff date: if nothing in that set matches a sample, no sequence deposited by then matched it either,
whatever the database happened to include.

Reads the candidate lists subset-index wrote, keeps the records collected before --cutoff, and takes up to
--per-lineage of each lineage so one huge lineage cannot crowd out the rest. Writes the selection as
subset_r32_candidates.tsv, the format subset-extract reads.
"""

import argparse
import csv
import glob
import os
import random
from collections import Counter, defaultdict


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--index", required=True, help="the directory subset-index wrote")
    p.add_argument("--out", required=True, help="directory for the id list")
    p.add_argument("--cutoff", default="2023-08-14", help="the reference database's date")
    p.add_argument("--per-lineage", type=int, default=200)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--groups", default="", help="only these index groups (default: all of them)")
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    rng = random.Random(args.seed)
    wanted_groups = set(args.groups.split()) if args.groups else None

    by_lineage = defaultdict(list)
    seen_group = Counter()
    too_late = no_date = 0

    for path in sorted(glob.glob(os.path.join(args.index, "candidates_*.tsv"))):
        group = os.path.basename(path)[len("candidates_"):-len(".tsv")]
        if wanted_groups and group not in wanted_groups:
            continue
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                date = (row.get("date") or "").strip()
                if len(date) < 10:                 # a partial date cannot be placed either side of the cutoff
                    no_date += 1
                    continue
                if date >= args.cutoff:
                    too_late += 1
                    continue
                seen_group[group] += 1
                by_lineage[row["lineage"]].append(dict(row, group=group))

    kept = []
    for lineage, rows in sorted(by_lineage.items()):
        rng.shuffle(rows)
        kept.extend(rows[: args.per_lineage])

    out_path = os.path.join(args.out, "subset_r32_candidates.tsv")
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["id", "strain", "accession", "lineage", "clade", "group"])
        for r in kept:
            w.writerow([r["id"], r["strain"], r["accession"], r["lineage"], r["clade"], r["group"]])

    report = os.path.join(args.out, "r32_candidates_report.txt")
    with open(report, "w") as rep:
        rep.write(f"cutoff\t{args.cutoff}\nper lineage\t{args.per_lineage}\nseed\t{args.seed}\n")
        rep.write(f"\nkept\t{len(kept)}\nlineages\t{len(by_lineage)}\n")
        rep.write(f"dropped: collected on or after the cutoff\t{too_late}\n")
        rep.write(f"dropped: no full collection date\t{no_date}\n")
        rep.write("\npre-cutoff records per index group\n")
        for g, n in seen_group.most_common():
            rep.write(f"  {g}\t{n}\n")
        rep.write("\nlineages with the most pre-cutoff candidates\n")
        for lin, rows in sorted(by_lineage.items(), key=lambda kv: -len(kv[1]))[:15]:
            rep.write(f"  {lin}\t{len(rows)}\n")

    print(open(report).read())
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()
