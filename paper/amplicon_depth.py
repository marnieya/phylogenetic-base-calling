#!/usr/bin/env python3
"""
Per-amplicon depth of each sample, from the samtools pileups (the reads the PP
calls use): one row per (sample, amplicon), next to the per-sample site
categories of summarize_depth_categories.py and joinable to them on `sample`.
Standard library plus phylobc's pileup parser (numpy), so it runs on the server.

  python amplicon_depth.py --pileups <dir>/*_files/*_piledup.txt --out amplicon_depth.tsv \\
      (--bed SCHEME.bed | --scheme-map SHEET.csv [SHEET.csv ...] --bed-dir DIR [--bed DEFAULT.bed])

The primer scheme of a sample: from --scheme-map (sample sheets with columns
Run and primer_scheme = a BED file name in --bed-dir) for its run, else --bed.
Simulated samples take --bed (ARTIC v5.3.2 for GENOMICON-Seq; for ART and the
custom simulation it is only a frame of reference regions).

Columns: sample, run, error_rate, depth (as in the site-category tables),
scheme, amplicon, pool, insert_start, insert_end, insert_length, mean_depth,
median_depth, pct_depth_<0..top-1, top plus> (over the insert), unique_start,
unique_end, unique_mean_depth (over the part of the insert no other amplicon
covers; see amplicons.py).
"""

import argparse
import csv
import os
import sys

import amplicons as amp
import depth_categories as dc
from summarize_depth_categories import parse_label


def sample_name(path):
    base = os.path.basename(path)
    return base[:-len("_piledup.txt")] if base.endswith("_piledup.txt") else os.path.splitext(base)[0]


def amplicon_rows(depths, amplicons, top):
    """One dict per amplicon from a per-position depth list (index 0 = position 1)."""
    rows = []
    n_pos = len(depths)
    at = lambda p: depths[p - 1] if 1 <= p <= n_pos else 0
    for a in amplicons:
        counts = {}
        for p in range(a.insert_start, a.insert_end + 1):
            d = at(p)
            counts[d] = counts.get(d, 0) + 1
        row = {"amplicon": a.number, "pool": a.pool, "insert_start": a.insert_start,
               "insert_end": a.insert_end, "insert_length": a.insert_end - a.insert_start + 1}
        s = dc.summarize_counts(counts, top)
        row.update({k: v for k, v in s.items() if k != "n_sites"})
        if a.unique_start is None:
            row.update(unique_start="", unique_end="", unique_mean_depth="")
        else:
            u = [at(p) for p in range(a.unique_start, a.unique_end + 1)]
            row.update(unique_start=a.unique_start, unique_end=a.unique_end, unique_mean_depth=sum(u) / len(u))
        rows.append(row)
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pileups", nargs="+", required=True, metavar="PILEUP")
    p.add_argument("--out", required=True)
    p.add_argument("--bed", help="primer BED for samples without an entry in --scheme-map")
    p.add_argument("--scheme-map", nargs="+", default=[], metavar="SHEET",
                   help="sample sheets with columns Run and primer_scheme (a BED file name in --bed-dir)")
    p.add_argument("--bed-dir", help="folder of the BED files named in --scheme-map")
    p.add_argument("--top", type=int, default=dc.DEPTH_CATEGORY_TOP)
    p.add_argument("--genome-length", type=int, default=dc.GENOME_LENGTH)
    a = p.parse_args(argv)
    if a.scheme_map and not a.bed_dir:
        p.error("--scheme-map needs --bed-dir")
    if not a.scheme_map and not a.bed:
        p.error("give --bed, or --scheme-map with --bed-dir")

    scheme_of = amp.read_scheme_map(a.scheme_map)
    schemes = {}

    def scheme_for(run):
        if run in scheme_of:
            bed = os.path.join(a.bed_dir, scheme_of[run])
        elif a.bed:
            bed = a.bed
        else:
            raise SystemExit(f"no primer scheme for run {run}: not in --scheme-map and no --bed")
        if bed not in schemes:
            schemes[bed] = amp.read_scheme(bed)
        return os.path.basename(bed), schemes[bed]

    cols = (["sample", "run", "error_rate", "depth", "scheme", "amplicon", "pool",
             "insert_start", "insert_end", "insert_length", "mean_depth", "median_depth"]
            + [f"pct_depth_{n}" for n in dc.depth_category_names(a.top)]
            + ["unique_start", "unique_end", "unique_mean_depth"])
    tmp = a.out + ".tmp"
    n_samples = n_rows = 0
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for path in sorted(a.pileups):
            sample = sample_name(path)
            run, error_rate, depth = parse_label(sample)
            scheme, amplicons = scheme_for(run)
            depths, _ = dc.pileup_depths(path, a.genome_length)
            for row in amplicon_rows(depths, amplicons, a.top):
                row.update(sample=sample, run=run, error_rate=error_rate, depth=depth, scheme=scheme)
                w.writerow([f"{row[c]:.4f}" if isinstance(row[c], float) else row[c] for c in cols])
                n_rows += 1
            n_samples += 1
    os.replace(tmp, a.out)
    print(f"wrote {a.out}: {n_samples} samples, {n_rows} rows ({', '.join(f'{os.path.basename(b)}: {len(s)} amplicons' for b, s in schemes.items())})")


if __name__ == "__main__":
    sys.exit(main())
