#!/usr/bin/env python3
"""For each sample, the closest reference-era sequence, and the sites that tell them apart (R3.2).

Takes one alignment holding both our samples' ground-truth genomes and the reference-era candidates, all in
the reference's coordinates, and for every sample reports the candidate with the fewest differences.

Positions are compared only where both sequences have an unambiguous base, so missing data neither creates
nor hides a difference; how many positions were compared is reported alongside every distance.

Writes
  nearest.tsv              one row per sample: nearest candidate, its lineage and date, distance, sites compared
  distinguishing_sites.tsv one row per sample and position: the sample's base and the neighbour's
  nearest_report.txt       totals, including how many samples have an identical sequence in the set
"""

import argparse
import bisect
import csv
import os
import sys

ACGT = set("ACGT")


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = line[1:].strip().split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks).upper()


def summarize(seq, ref):
    """Differences from the reference, and the runs of positions with no unambiguous base."""
    muts = {}
    runs_start, runs_end = [], []
    in_run = False
    for i, base in enumerate(seq):
        if base in ACGT:
            if in_run:
                runs_end.append(i)
                in_run = False
            if base != ref[i]:
                muts[i] = base
        else:
            if not in_run:
                runs_start.append(i)
                in_run = True
    if in_run:
        runs_end.append(len(seq))
    return muts, runs_start, runs_end, sum(e - s for s, e in zip(runs_start, runs_end))


def masked(pos, runs_start, runs_end):
    i = bisect.bisect_right(runs_start, pos) - 1
    return i >= 0 and pos < runs_end[i]


def overlap(a, b):
    """Positions masked in both sequences, so a pair's comparable positions can be counted exactly."""
    a_s, a_e = a[1], a[2]
    b_s, b_e = b[1], b[2]
    i = j = total = 0
    while i < len(a_s) and j < len(b_s):
        lo = max(a_s[i], b_s[j])
        hi = min(a_e[i], b_e[j])
        if hi > lo:
            total += hi - lo
        if a_e[i] < b_e[j]:
            i += 1
        else:
            j += 1
    return total


def distance(a, b, ref):
    """Differences between two summarized sequences, over positions unambiguous in both."""
    a_muts, a_s, a_e, _ = a
    b_muts, b_s, b_e, _ = b
    diffs = []
    for pos in set(a_muts) | set(b_muts):
        if masked(pos, a_s, a_e) or masked(pos, b_s, b_e):
            continue
        base_a = a_muts.get(pos, ref[pos])
        base_b = b_muts.get(pos, ref[pos])
        if base_a != base_b:
            diffs.append((pos, base_a, base_b))
    return diffs


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--alignment", required=True, help="samples and candidates, in reference coordinates")
    p.add_argument("--samples", required=True, help="one sample id per line (ids as in the alignment)")
    p.add_argument("--reference", required=True)
    p.add_argument("--candidate-metadata", help="subset_r32_candidates.tsv, for lineage and date")
    p.add_argument("--min-covered", type=float, default=0.9,
                   help="a candidate must have an unambiguous base at this fraction of positions. Without it "
                        "a mostly-N sequence has almost nothing to disagree with and wins every comparison")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)
    ref = next(iter(read_fasta(args.reference)))[1].upper()
    sample_ids = [l.strip() for l in open(args.samples) if l.strip()]
    sample_set = set(sample_ids)

    meta = {}
    if args.candidate_metadata:
        with open(args.candidate_metadata, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
                meta[row["id"]] = row

    samples, candidates = {}, {}
    ref_name = None
    for name, seq in read_fasta(args.alignment):
        if len(seq) != len(ref):
            sys.exit(f"{name}: {len(seq)} columns, the reference has {len(ref)}; "
                     "align everything against it with --keeplength")
        if seq == ref and ref_name is None and name not in sample_set:
            ref_name = name
            continue
        (samples if name in sample_set else candidates)[name] = summarize(seq, ref)

    # Drop candidates with too much missing data: they have little to disagree with, so they would be
    # "nearest" to everything. Samples are kept whatever their coverage, and theirs is reported per row.
    floor = args.min_covered * len(ref)
    thin = [cid for cid, c in candidates.items() if len(ref) - c[3] < floor]
    for cid in thin:
        del candidates[cid]

    missing = [s for s in sample_ids if s not in samples]
    if missing:
        print(f"WARNING: {len(missing)} samples are not in the alignment: {', '.join(missing[:5])}"
              + (" ..." if len(missing) > 5 else ""), file=sys.stderr)
    if not candidates:
        sys.exit("no candidate sequences in the alignment")

    rows, site_rows = [], []
    identical = 0
    for sid in sample_ids:
        if sid not in samples:
            continue
        best_id, best_diffs = None, None
        for cid, cand in candidates.items():
            diffs = distance(samples[sid], cand, ref)
            if best_diffs is None or len(diffs) < len(best_diffs):
                best_id, best_diffs = cid, diffs
                if not diffs:
                    break
        s_masked = samples[sid][3]
        c_masked = candidates[best_id][3]
        compared = len(ref) - (s_masked + c_masked - overlap(samples[sid], candidates[best_id]))
        info = meta.get(best_id, {})
        rows.append([sid, best_id, info.get("lineage", ""), info.get("group", ""),
                     len(best_diffs), compared, len(ref) - s_masked, len(candidates)])
        if not best_diffs:
            identical += 1
        for pos, base_s, base_c in sorted(best_diffs):
            site_rows.append([sid, pos + 1, base_s, base_c, ref[pos]])

    with open(os.path.join(args.out, "nearest.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "nearest_id", "nearest_lineage", "nearest_group",
                    "distance", "positions_compared", "sample_positions_unambiguous",
                    "candidates_searched"])
        w.writerows(rows)

    with open(os.path.join(args.out, "distinguishing_sites.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "position", "sample_base", "nearest_base", "reference_base"])
        w.writerows(site_rows)

    dists = sorted(r[4] for r in rows)
    compared = sorted(r[5] for r in rows)
    with open(os.path.join(args.out, "nearest_report.txt"), "w") as rep:
        rep.write(f"samples\t{len(rows)}\ncandidates searched\t{len(candidates)}\n")
        rep.write(f"candidates dropped, under {args.min_covered:.0%} unambiguous\t{len(thin)}\n")
        rep.write(f"samples with an identical sequence among the candidates\t{identical}\n")
        if dists:
            rep.write(f"distance: min {dists[0]}, median {dists[len(dists) // 2]}, max {dists[-1]}\n")
        if compared:
            rep.write(f"positions compared: min {compared[0]}, median "
                      f"{compared[len(compared) // 2]}, max {compared[-1]} of {len(ref)}\n")
        rep.write(f"distinguishing sites in all\t{len(site_rows)}\n")
    print(open(os.path.join(args.out, "nearest_report.txt")).read())


if __name__ == "__main__":
    main()
