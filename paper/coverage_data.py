"""
Coverage-data pipeline: reads the aggregated per-position depth tables
built from the samtools pileups by aggregate_depth.py (the reads the PP calls
use) and computes the per-position summaries plot_supp_figures.py's coverage
plots need. The preprint's tables (all_coverage_plots_*.txt, from viral-ngs'
coverage plots: bedtools genomecov, both mates counted where a pair overlaps)
have the same column layout and can still be read by passing their path. Plot-agnostic, same
separation as roc_real_data.py / roc_sim_data.py.

Both input files are large (real: ~2.4M rows / 81 Runs, sim: ~5.9M rows
/ ~80 sample_ids x 3 error_rates), so reading is manual-split streaming
rather than csv.reader/pandas, and the readers accumulate running
(sum, count) per position rather than holding every Run's/sample's own
value.

Assumes (not re-validated row by row) that every Run/sample contributes
exactly one row per position 1..GENOME_LENGTH, as aggregate_depth.py
writes them.

read_real_coverage_by_filter is the exception to the "running (sum, count)
per position" streaming pattern above: it collapses across positions within
each (Run, FILTER value) group instead of across Runs within each position,
so its accumulators are bounded by Runs x filter values x depth columns
(tiny) rather than GENOME_LENGTH, and it needs no array('d')/array('L').
"""

from array import array

from plot_common import GENOME_LENGTH

COVERAGE_DIR = "coverage_only"
REAL_COVERAGE_PATH = f"{COVERAGE_DIR}/all_depth_pileup_real.txt"
SIM_COVERAGE_PATH  = f"{COVERAGE_DIR}/all_depth_pileup_sim.txt"

# Canonical depth-column order -- real's is the superset (sim's depths are
# a strict subset, sharing the same "avg_depth_<D>x" naming: sim never has
# 15x/10x/20x/full). plot_supp_figures.py assigns one color per entry here
# and looks colors up by name in both coverage_real and coverage_sim, so a
# shared depth (e.g. avg_depth_5x) gets the same color in both plots --
# assigning colors independently per plot by local enumeration index would
# silently drift apart once the two datasets have different column counts,
# even for depths they share.
ALL_DEPTH_COLS = [
    "avg_depth_20x", "avg_depth_15x", "avg_depth_10x", "avg_depth_5x",
    "avg_depth_4x", "avg_depth_3x", "avg_depth_2x", "avg_depth_1x",
    "avg_depth_0.8x", "avg_depth_0.5x", "avg_depth_0.2x", "avg_depth_full",
]


def depth_col_sort_key(col):
    """Sort key for an 'avg_depth_<D>x' / 'avg_depth_full' column name --
    numeric depths ascending, 'full' last (mirrors
    roc_sim_data._depth_sort_key's 'full'-goes-last convention, though the
    source coverage files themselves already list depths loosest-first;
    this is for when column order needs to be re-derived, e.g. from a
    dict's keys)."""
    if col == "avg_depth_full":
        return float("inf")
    try:
        return float(col[len("avg_depth_"):-1])  # strip 'avg_depth_' and trailing 'x'
    except ValueError:
        return float("inf")


def fmt_depth_col(col):
    """'avg_depth_20x' -> '20x', 'avg_depth_full' -> 'full'."""
    if col == "avg_depth_full":
        return "full"
    return col[len("avg_depth_"):]


def read_real_coverage(path=REAL_COVERAGE_PATH):
    """
    Returns (depth_cols, mean_by_depth):
      depth_cols     : the header's depth column names, in file order.
      mean_by_depth  : {depth_col: [mean avg_depth across Runs at pos]},
                       one list per depth_col, length GENOME_LENGTH
                       (index 0 = pos 1). NaN at any position no Run
                       contributed a value for.
    """
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        depth_cols = header[2:]
        n_depths = len(depth_cols)
        sums   = [array("d", [0.0]) * GENOME_LENGTH for _ in range(n_depths)]
        counts = [array("L", [0]) * GENOME_LENGTH for _ in range(n_depths)]

        for line in f:
            fields = line.rstrip("\n").split("\t")
            idx = int(fields[1]) - 1
            if not (0 <= idx < GENOME_LENGTH):
                continue
            for i in range(n_depths):
                sums[i][idx] += float(fields[2 + i])
                counts[i][idx] += 1

    mean_by_depth = {
        depth_cols[i]: [
            (sums[i][p] / counts[i][p]) if counts[i][p] else float("nan")
            for p in range(GENOME_LENGTH)
        ]
        for i in range(n_depths)
    }
    return depth_cols, mean_by_depth


def read_sim_coverage(path=SIM_COVERAGE_PATH):
    """
    Returns (depth_cols, error_rates, mean_by_error_depth):
      depth_cols          : the header's depth column names, in file order.
      error_rates          : error_rate values, discovered from the data
                              (sorted), not hardcoded.
      mean_by_error_depth  : {error_rate: {depth_col: [mean avg_depth
                              across sample_ids at pos]}}, same shape/NaN
                              convention as read_real_coverage's
                              mean_by_depth, one level deeper.
    """
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        depth_cols = header[3:]
        n_depths = len(depth_cols)
        sums   = {}  # error_rate -> [array('d', ...) per depth]
        counts = {}  # error_rate -> [array('L', ...) per depth]

        for line in f:
            fields = line.rstrip("\n").split("\t")
            error_rate = fields[1]
            idx = int(fields[2]) - 1
            if not (0 <= idx < GENOME_LENGTH):
                continue
            if error_rate not in sums:
                sums[error_rate]   = [array("d", [0.0]) * GENOME_LENGTH for _ in range(n_depths)]
                counts[error_rate] = [array("L", [0]) * GENOME_LENGTH for _ in range(n_depths)]
            for i in range(n_depths):
                sums[error_rate][i][idx] += float(fields[3 + i])
                counts[error_rate][i][idx] += 1

    error_rates = sorted(sums.keys())
    mean_by_error_depth = {
        error_rate: {
            depth_cols[i]: [
                (sums[error_rate][i][p] / counts[error_rate][i][p])
                if counts[error_rate][i][p] else float("nan")
                for p in range(GENOME_LENGTH)
            ]
            for i in range(n_depths)
        }
        for error_rate in error_rates
    }
    return depth_cols, error_rates, mean_by_error_depth


def read_real_coverage_by_filter(pos_filter, depth_cols, path=REAL_COVERAGE_PATH):
    """
    Per-Run, per-FILTER-category mean avg_depth at each of `depth_cols`, for
    plot_supp_figures.py's "coverage by quality flag" violin row (the bottom
    row of coverage_all_pileup.pdf) -- unlike read_real_coverage's cross-Run,
    per-position means, this keeps one value per (Run, filter_value,
    depth_col): the mean avg_depth, *for that Run alone*, across every
    position carrying that FILTER value. `pos_filter` is
    roc_real_data.load_filter_metadata's {pos: FILTER value} dict; positions
    absent from it are implicitly "pass", same convention as the rest of the
    real pipeline (roc_real_data.py, compute_filter_lengths). `depth_cols`
    restricts accumulation to just the requested columns (e.g. the subset of
    ALL_DEPTH_COLS overlapping real.SUBSAMPLE_ORDER's depths) -- unlike
    read_real_coverage, which always reads every depth column the file has.

    Every row contributes to exactly one (filter_value, depth_col) count per
    Run (one row = one position), so a single per-(Run, filter_value) count
    covers all of that Run's requested depth columns -- unlike
    read_real_coverage's per-position accumulators, this never needs
    GENOME_LENGTH-sized arrays, since the output is bounded by
    Runs x filter values x depth_cols (tiny), not by position.

    Returns {Run: {filter_value: {depth_col: mean_avg_depth}}}.
    """
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        file_depth_cols = header[2:]
        col_idx = [file_depth_cols.index(c) for c in depth_cols]
        n = len(depth_cols)

        sums   = {}  # Run -> filter_value -> [sum per depth_cols entry]
        counts = {}  # Run -> filter_value -> position count contributing to that sum

        for line in f:
            fields = line.rstrip("\n").split("\t")
            run = fields[0]
            pos = int(fields[1])
            filt = pos_filter.get(pos, "pass")

            run_sums = sums.setdefault(run, {})
            s = run_sums.setdefault(filt, [0.0] * n)
            for i, ci in enumerate(col_idx):
                s[i] += float(fields[2 + ci])

            run_counts = counts.setdefault(run, {})
            run_counts[filt] = run_counts.get(filt, 0) + 1

    mean_by_run_filter = {}
    for run, run_sums in sums.items():
        run_counts = counts[run]
        mean_by_run_filter[run] = {
            filt: {depth_cols[i]: s[i] / run_counts[filt] for i in range(n)}
            for filt, s in run_sums.items()
        }
    return mean_by_run_filter



# ---------------------------------------------------------------------------
# Per-sample depth distribution (categories in depth_categories.py): one
# summary per (sample, depth column) of an aggregated depth table -- the
# pileup tables from aggregate_depth.py, or the preprint's coverage tables
# (bedtools genomecov: both mates counted where a pair overlaps).

def summarize_depth_categories(path, top=None):
    """
    Reads an aggregated depth table (all_depth_pileup_real.txt, with id
    column Run, or all_depth_pileup_sim.txt, with id columns sample_id and
    error_rate, or the preprint's all_coverage_plots_*.txt; then pos, then
    one avg_depth_<D>x column per depth) and
    summarizes each (sample, depth column) over all its positions.

    Returns (id_cols, depth_cols, rows); each row is a dict with the id
    columns, 'depth' (e.g. '1x', 'full') and the fields of
    depth_categories.summarize_counts.
    """
    import depth_categories as dc
    top = dc.DEPTH_CATEGORY_TOP if top is None else top
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        n_id = header.index("pos")
        id_cols, depth_cols = header[:n_id], header[n_id + 1:]
        # (sample id tuple, depth column index) -> {depth value: number of sites}
        counts = {}
        for line in f:
            fields = line.rstrip("\n").split("\t")
            key = tuple(fields[:n_id])
            for i, raw in enumerate(fields[n_id + 1:]):
                value = int(float(raw))
                c = counts.setdefault((key, i), {})
                c[value] = c.get(value, 0) + 1

    rows = []
    for (key, i), c in sorted(counts.items(),
                              key=lambda kv: (kv[0][0], depth_col_sort_key(depth_cols[kv[0][1]]))):
        row = dict(zip(id_cols, key))
        row["depth"] = fmt_depth_col(depth_cols[i])
        row.update(dc.summarize_counts(c, top))
        rows.append(row)
    return id_cols, depth_cols, rows
