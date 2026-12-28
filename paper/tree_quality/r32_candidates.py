#!/usr/bin/env python3
"""Choose the reference-era sequences our samples are compared against (R3.2).

The reviewers ask how far each sample is from the closest haplotype in the reference database, and the
database's own MSA is not in hand. The stand-in is every pool sequence deposited before the database's
cutoff date: if nothing in that set matches a sample, no sequence available by then matched it either,
whatever the database happened to include.

Deposit date, not collection date. The two differ in both directions and both directions matter here: a
genome collected days before the cutoff but submitted months after it was never in the database, and
GenBank collection dates are sometimes plainly wrong - the first real run was won by JN.1 genomes dated
2020 and 2021, submitted in 2024 under PP accessions, which made every sample look ~8 mutations from the
reference era instead of ~30.

Reads the candidate lists subset-index wrote, keeps the records deposited before --cutoff, and takes up to
--per-lineage of each lineage so one huge lineage cannot crowd out the rest. Writes the selection as
subset_r32_candidates.tsv, the format subset-extract reads.
"""

import argparse
import csv
import glob
import os
import random
import sys
from collections import Counter, defaultdict


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--index", required=True, help="the directory subset-index wrote")
    p.add_argument("--out", required=True, help="directory for the id list")
    p.add_argument("--cutoff", default="2023-08-14", help="the reference database's date")
    p.add_argument("--date-field", choices=("date_submitted", "date"), default="date_submitted",
                   help="which date the cutoff applies to. date_submitted is the one that says whether a "
                        "sequence could have been in the database; date (collection) is a poor proxy and is "
                        "offered only for comparison")
    p.add_argument("--per-lineage", type=int, default=200)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--groups", default="", help="only these index groups (default: all of them)")
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    rng = random.Random(args.seed)
    wanted_groups = set(args.groups.split()) if args.groups else None

    by_lineage = defaultdict(list)
    seen_group = Counter()
    too_late = no_date = no_value = 0

    for path in sorted(glob.glob(os.path.join(args.index, "candidates_*.tsv"))):
        group = os.path.basename(path)[len("candidates_"):-len(".tsv")]
        if wanted_groups and group not in wanted_groups:
            continue
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
            if args.date_field not in (reader.fieldnames or []):
                sys.exit(
                    f"{os.path.basename(path)} has no '{args.date_field}' column (it has: "
                    + ", ".join(reader.fieldnames or []) + ").\n"
                    "Deposit dates come from metadata that records them, e.g. the Nextstrain open build's\n"
                    "metadata.tsv.zst (data.nextstrain.org/files/ncov/open/), which has date_submitted.\n"
                    "Re-run subset-index against such a file, or pass --date-field date to filter on\n"
                    "collection date instead - which is not the same question and understates the distances.")
            for row in reader:
                date = (row.get(args.date_field) or "").strip()
                if not date:
                    no_value += 1
                    continue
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
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "strain", "accession", "lineage", "clade", "group"])
        for r in kept:
            w.writerow([r["id"], r["strain"], r["accession"], r["lineage"], r["clade"], r["group"]])

    report = os.path.join(args.out, "r32_candidates_report.txt")
    with open(report, "w") as rep:
        rep.write(f"cutoff\t{args.cutoff}\ndate used\t{args.date_field}\n"
                  f"per lineage\t{args.per_lineage}\nseed\t{args.seed}\n")
        rep.write(f"\nkept\t{len(kept)}\nlineages\t{len(by_lineage)}\n")
        rep.write(f"dropped: {args.date_field} on or after the cutoff\t{too_late}\n")
        rep.write(f"dropped: {args.date_field} empty\t{no_value}\n")
        rep.write(f"dropped: {args.date_field} partial\t{no_date}\n")
        rep.write("\nrecords before the cutoff, per index group\n")
        for g, n in seen_group.most_common():
            rep.write(f"  {g}\t{n}\n")
        rep.write("\nlineages with the most candidates before the cutoff\n")
        for lin, rows in sorted(by_lineage.items(), key=lambda kv: -len(kv[1]))[:15]:
            rep.write(f"  {lin}\t{len(rows)}\n")

    print(open(report).read())

    if not kept:
        total = too_late + no_value + no_date
        message = [f"no candidates: every one of {total} records was dropped."]
        if no_value == total:
            message.append(
                f"Every record's {args.date_field} is empty. The index writes that column whether or not the\n"
                "metadata had one, so this means the metadata did not: check 'columns used' in the index's\n"
                "index_report.txt. Deposit dates come from metadata that records them, e.g. the Nextstrain open\n"
                "build's metadata.tsv.zst (data.nextstrain.org/files/ncov/open/).")
        elif no_value:
            message.append(f"{no_value} records have no {args.date_field} and {too_late} were deposited on or "
                           f"after {args.cutoff}.")
        else:
            message.append(f"All {too_late} dated records were deposited on or after {args.cutoff}, which is "
                           "unlikely for an archive spanning 2020 onwards: check the date format in the index.")
        sys.exit("\n".join(message))
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()
