#!/usr/bin/env python3
"""Choose the sequences of every reference subset, from the groups subset-index counted.

Three representation levels (user, 2026-12-24), each at every reference size N:

  all    one sequence per Omicron lineage of our samples (as many lineages as the index found)
  one    exactly one Omicron sequence, from a lineage that is not one of ours
  none   no Omicron at all

The remaining slots are always non-Omicron, in equal parts from the backbone groups (alpha, beta, gamma,
delta). A backbone group with too few candidates gives what it has and the shortfall is spread over the
others; every subset reports what it actually got.

Draws are nested: within a group the candidates are shuffled once per seed, and a subset of size q takes the
first q. A smaller N is therefore a subset of a larger one, so differences between sizes are not draw noise.

Writes, under --out:
  subset_<scheme>_n<N>_s<seed>.tsv   id, strain, accession, lineage, clade, group
  subsets_summary.tsv                one row per subset: what was asked for and what it got
  subsets_report.txt                 shortfalls and other warnings

The reference genome is not drawn from the pool: the alignment stage adds it to every subset (it roots the
tree and fixes the coordinates).
"""

import argparse
import csv
import os
import random
import zlib

BACKBONE = ["alpha", "beta", "gamma", "delta"]


def load_group(index_dir, group):
    path = os.path.join(index_dir, f"candidates_{group}.tsv")
    if not os.path.exists(path):
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def rng_for(*parts):
    seed = zlib.crc32("|".join(str(p) for p in parts).encode())
    return random.Random(seed)


def shuffled(rows, *seed_parts):
    out = list(rows)
    rng_for(*seed_parts).shuffle(out)
    return out


def quotas(total, groups, available):
    """Equal parts over groups, shortfalls spread over the groups that still have candidates."""
    want = {g: 0 for g in groups}
    left = total
    pool = [g for g in groups]
    while left > 0 and pool:
        share, extra = divmod(left, len(pool))
        if share == 0:
            # fewer slots than groups: give one each, in order, to the groups with room
            for g in pool[:left]:
                want[g] += 1
            left = 0
            break
        left = 0
        for i, g in enumerate(pool):
            take = share + (1 if i < extra else 0)
            room = available[g] - want[g]
            if take > room:
                left += take - room
                want[g] = available[g]
            else:
                want[g] += take
        pool = [g for g in pool if available[g] - want[g] > 0]
    return want


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--index", required=True, help="the directory subset-index wrote")
    p.add_argument("--out", required=True)
    p.add_argument("--our-lineages", required=True)
    p.add_argument("--ns", default="100 500 1000 5000")
    p.add_argument("--seeds", default="1")
    p.add_argument("--schemes", default="all one none")
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    our = [l.strip() for l in open(args.our_lineages) if l.strip() and not l.startswith("#")]
    ns = [int(x) for x in args.ns.split()]
    seeds = [int(x) for x in args.seeds.split()]
    schemes = args.schemes.split()

    our_groups = {lin: load_group(args.index, f"our_{lin}") for lin in our}
    found = {lin: rows for lin, rows in our_groups.items() if rows}
    omicron_other = load_group(args.index, "omicron_other")
    backbone = {g: load_group(args.index, g) for g in BACKBONE}

    warnings = []
    missing = [lin for lin in our if lin not in found]
    if missing:
        warnings.append(f"no candidates for {len(missing)} of our lineages: {', '.join(missing)}")
    if not omicron_other:
        warnings.append("no omicron_other candidates: the 'one' scheme cannot be built")
    for g in BACKBONE:
        if not backbone[g]:
            warnings.append(f"no candidates in backbone group {g}")

    summary_path = os.path.join(args.out, "subsets_summary.tsv")
    with open(summary_path, "w", newline="") as sfh:
        summary = csv.writer(sfh, delimiter="\t", lineterminator="\n")
        summary.writerow(
            ["scheme", "n_requested", "seed", "n_selected", "omicron", "lineages_covered"]
            + [f"n_{g}" for g in BACKBONE] + ["shortfall"]
        )

        for scheme in schemes:
            for n in ns:
                for seed in seeds:
                    rows, omicron_rows = [], []
                    if scheme == "all":
                        for lin in sorted(found):
                            pick = shuffled(found[lin], "our", lin, seed)[:1]
                            omicron_rows += [dict(r, group=f"our_{lin}") for r in pick]
                    elif scheme == "one":
                        pick = shuffled(omicron_other, "omicron_other", seed)[:1]
                        omicron_rows += [dict(r, group="omicron_other") for r in pick]
                    elif scheme != "none":
                        raise SystemExit(f"unknown scheme: {scheme}")

                    if len(omicron_rows) > n:
                        warnings.append(
                            f"{scheme} N={n}: {len(omicron_rows)} Omicron sequences do not fit; "
                            f"the subset is Omicron only"
                        )
                        omicron_rows = omicron_rows[:n]

                    want = quotas(n - len(omicron_rows), BACKBONE,
                                  {g: len(backbone[g]) for g in BACKBONE})
                    back_rows = []
                    for g in BACKBONE:
                        take = shuffled(backbone[g], g, seed)[: want[g]]
                        back_rows += [dict(r, group=g) for r in take]

                    rows = omicron_rows + back_rows
                    shortfall = n - len(rows)
                    if shortfall:
                        warnings.append(
                            f"{scheme} N={n} seed={seed}: {len(rows)} sequences, {shortfall} short "
                            f"(backbone candidates exhausted)"
                        )

                    out_path = os.path.join(args.out, f"subset_{scheme}_n{n}_s{seed}.tsv")
                    with open(out_path, "w", newline="") as fh:
                        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
                        w.writerow(["id", "strain", "accession", "lineage", "clade", "group"])
                        for r in rows:
                            w.writerow([r["id"], r["strain"], r["accession"],
                                        r["lineage"], r["clade"], r["group"]])

                    counts = {g: sum(1 for r in rows if r["group"] == g) for g in BACKBONE}
                    summary.writerow(
                        [scheme, n, seed, len(rows), len(omicron_rows),
                         len({r["lineage"] for r in omicron_rows})]
                        + [counts[g] for g in BACKBONE] + [shortfall]
                    )

    with open(os.path.join(args.out, "subsets_report.txt"), "w") as rep:
        rep.write(f"our lineages with candidates\t{len(found)} of {len(our)}\n")
        rep.write(f"omicron_other candidates\t{len(omicron_other)}\n")
        for g in BACKBONE:
            rep.write(f"{g} candidates\t{len(backbone[g])}\n")
        rep.write("\nwarnings\n")
        if warnings:
            for w in dict.fromkeys(warnings):
                rep.write(f"  {w}\n")
        else:
            rep.write("  none\n")

    print(open(os.path.join(args.out, "subsets_report.txt")).read())
    with open(summary_path) as fh:
        print(fh.read())


if __name__ == "__main__":
    main()
