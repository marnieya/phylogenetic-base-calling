"""
Depth distribution of a sample: the share of sites with 0, 1, 2, 3 or >= 4
reads, plus mean and median depth. Standard library only (plus phylobc's
pileup parser), so it also runs on the server next to the pileups.

Two sources of per-site depth:
- pileup_depth_counts: a samtools mpileup file, counting reads exactly as
  phylobc's calling does (one read per base in column 5, after
  strip_read_markers). These are the reads the PP calls use: mpileup has
  already dropped bases below its minimum base quality (13 by default) and,
  where it detects overlapping mates, keeps one of the two.
- coverage_data.summarize_depth_categories: an aggregated depth table, as
  built from the pileups by aggregate_depth.py (same depths as above). The
  preprint's tables came from viral-ngs' coverage plots instead (bedtools
  genomecov: every aligned read, both mates where a pair overlaps), which
  overstate the depth the calls see (2026-12-10: pileup mean ~0.65x theirs).
"""

import os
import sys

DEPTH_CATEGORY_TOP = 4  # categories 0, 1, ..., TOP-1 exactly, then ">= TOP"
GENOME_LENGTH = 29903   # Wuhan-Hu-1 (MN908947.3); positions absent from a pileup count as depth 0

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from phylobc.pileup import strip_read_markers  # noqa: E402


def depth_category_names(top=DEPTH_CATEGORY_TOP):
    """['0', '1', '2', '3', '4plus'] for top=4."""
    return [str(k) for k in range(top)] + [f"{top}plus"]


def median_from_counts(counts, n):
    """Median of n values given as {value: how many}; the mean of the two
    middle values when n is even."""
    lo_rank, hi_rank = (n - 1) // 2, n // 2  # 0-based ranks of the middle value(s)
    seen, lo = 0, None
    for value in sorted(counts):
        seen += counts[value]
        if lo is None and seen > lo_rank:
            lo = value
        if seen > hi_rank:
            return (lo + value) / 2
    return float("nan")


def summarize_counts(counts, top=DEPTH_CATEGORY_TOP):
    """{depth: number of sites} -> n_sites, mean_depth, median_depth and
    pct_depth_<category> for each of depth_category_names(top): the percentage
    of sites with exactly that many reads, or >= top for the last one."""
    n = sum(counts.values())
    per_category = [counts.get(k, 0) for k in range(top)]
    per_category.append(n - sum(per_category))
    out = {
        "n_sites": n,
        "mean_depth": sum(v * m for v, m in counts.items()) / n,
        "median_depth": median_from_counts(counts, n),
    }
    for name, m in zip(depth_category_names(top), per_category):
        out[f"pct_depth_{name}"] = 100.0 * m / n
    return out


def pileup_depths(path, genome_length=GENOME_LENGTH):
    """
    Per-position depth of one mpileup file: a list of genome_length ints
    (index 0 = position 1), depth = the reads phylobc would use at that
    position. Positions missing from the file have depth 0, as do lines whose
    depth column is 0 (mpileup prints '*' as the bases there). Also returns
    how many lines' column 4 differs from that count (mpileup versions differ
    in whether column 4 counts reads before or after the base-quality filter).
    """
    depths = [0] * genome_length
    n_col4_differs = 0
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            pos = int(fields[1])
            if not 1 <= pos <= genome_length:
                continue
            d = 0 if fields[3] == "0" else len(strip_read_markers(fields[4]))
            if fields[3] != str(d):
                n_col4_differs += 1
            depths[pos - 1] = d
    return depths, n_col4_differs


def pileup_depth_counts(path, genome_length=GENOME_LENGTH):
    """{depth: number of sites} over positions 1..genome_length of one mpileup
    file (see pileup_depths), and the number of lines whose column 4 differs."""
    depths, n_col4_differs = pileup_depths(path, genome_length)
    counts = {}
    for d in depths:
        counts[d] = counts.get(d, 0) + 1
    return counts, n_col4_differs
