"""
Scoring-scheme table (interim script for analysis request Q2; R1.6, R1.27, R2.6; not part of the final repo).

    python scoring_table.py --root $OUT --out <folder> [--datasets real ont sim_custom sim_art sim_gs]

Per dataset (custom simulation per error rate), per depth (0.8, 1, 3, 5, 10, 20x) and per method, one row:
SA at every min_coverage the run made (real and simulations 0-3; ONT: ARTIC minimum depth 1-3) and PP (MLE prior
scaling) at three thresholds: 0 (no threshold), the recommended 1 - 1e-5, and a strict one, the call-rate
crossover with SA (the most stringent threshold whose mean call rate still reaches SA's at the placed setting,
as in the preprint's crossover table).

Sites. A unit's call-file rows are the reference positions with reads in its pileup where the ground truth has a
base (no ground-truth N, no indel column). Those rows are the "sites with reads" (T_reads). Every method is
scored at these rows only, as in the figures; SA's bases at sites without reads (min_coverage 0 fills them with the
reference) are not scored.

Per unit and method, with C = called rows (not N or -), A = correct (IUPAC codes scored fractionally, as now):
  C_over_T              C / 29,903 (our call rate)
  C_over_reads          C / T_reads
  A_over_C              our accuracy
  errors_per_10k_called (1 - A/C) x 10,000
  errors_per_10k_genome (C - A) / 29,903 x 10,000
  wrong_bases_per_genome  C - A
  A_over_T_reads        (A + 0.25 x (T_reads - C)) / T_reads: the reviewer's score, an uncalled site scored 0.25
  A_over_T_genome       (A + 0.25 x (29,903 - C)) / 29,903
Rows are means over the units with calls. A unit whose SA assembly at a setting has no called base (empty, or no
called base at its sites) is left out of that SA row, as decided (2026-12-21); each SA row also gives how many
were left out and the mean call rate with them counted as 0. Units without call files are not in the table (counted
per dataset in the summary).

SA at the other settings comes from that setting's indexing MSA (<prefix>_gt_ref_msa.fasta: ground truth,
reference, assembly), read at the same reference positions; the ground truth is the call file's. Check: at the
placed setting the MSA's assembly must give the call file's SA column; mismatches are counted and printed.

Writes scoring_table.tsv (one row per dataset, depth, method), scoring_units.tsv (one row per unit and method) and
prints a short summary with the two comparisons the R1.6 / R1.27 replies rest on.
"""

import argparse
import csv
import os
import sys

from compare_nucleotides import compare_nucleotides
from plot_common import GENOME_LENGTH, THRESHOLDS, THRESHOLDS_LOG10, N_THRESHOLDS

MLE_FILE = "all_calls_pr_scalingMLE_precise.txt"
DEPTHS = ["0.8", "1", "3", "5", "10", "20"]
RECOMMENDED = 1 - 1e-5
REC_IDX = min(range(N_THRESHOLDS), key=lambda i: abs(THRESHOLDS[i] - RECOMMENDED))
ZERO_IDX = N_THRESHOLDS - 1          # threshold 0: every row with a PP base
N_SCORE = 0.25                       # an uncalled site in the reviewer's A/T

# dataset key -> (call-file folder, kind, placed SA setting, SA settings, setting label)
DATASETS = {
    "real":       ("real_current", "real", 3, (0, 1, 2, 3), "min_coverage"),
    "ont":        ("real_ont",     "real", 3, (1, 2, 3),    "ARTIC minimum depth"),
    "sim_custom": ("sim_custom",   "sim",  0, (0, 1, 2, 3), "min_coverage"),
    "sim_art":    ("sim_art",      "sim",  0, (0, 1, 2, 3), "min_coverage"),
    "sim_gs":     ("sim_gs",       "sim",  0, (0, 1, 2, 3), "min_coverage"),
}
METRICS = ["C_over_T", "C_over_reads", "A_over_C", "errors_per_10k_called", "errors_per_10k_genome",
           "wrong_bases_per_genome", "A_over_T_reads", "A_over_T_genome"]


# ---------------------------------------------------------------------------
# Paths

def parse_label(label, kind):
    """(unit dir name, prefix, group, depth) of a call-file sample label, or None for full depth / other depths."""
    if kind == "real":
        run, sep, d = label.partition("_sub")
        if not sep:
            return None
        return run, label, "-", d
    epi, _, rest = label.partition("_err_")
    model, _, tail = rest.partition(".simulated_")
    if not tail.endswith("x_cov"):
        return None
    return epi, label, model, tail[:-len("x_cov")]


def msa_path(root, ds, unit, prefix, setting):
    """The indexing MSA of SA at a setting, or a marker path (no_called_bases) when the assembly was empty."""
    folder, _, placed, _, _ = DATASETS[ds]
    if setting == placed:
        d = os.path.join(root, folder, f"{unit}_files")
    elif ds == "real":
        d = os.path.join(root, "real_mincov", f"mincov{setting}", f"{unit}_files")
    elif ds == "ont":
        d = os.path.join(root, "ont_mincov", f"mincov{setting}", f"{unit}_files")
    else:
        d = os.path.join(root, "sim_mincov", ds, f"mincov{setting}", f"{unit}_files")
    for name in (f"{prefix}_gt_ref_msa.fasta", f"{prefix}_pwise_msa.fasta"):
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p, "msa"
    if os.path.exists(os.path.join(d, f"{prefix}.no_called_bases")):
        return None, "empty"
    return None, "missing"


def assembly_on_reference(path):
    """The assembly's characters at the reference's non-gap columns (records: ground truth, reference, assembly)."""
    seqs, cur = [], None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                cur = []
                seqs.append(cur)
            elif cur is not None:
                cur.append(line)
    seqs = ["".join(s) for s in seqs]
    if len(seqs) < 3:
        raise ValueError(f"{path}: expected 3 records (ground truth, reference, assembly), found {len(seqs)}")
    ref, asm = seqs[1], seqs[2]
    return "".join(a for a, r in zip(asm, ref) if r != "-").upper()


# ---------------------------------------------------------------------------
# Scoring

def first_passing(pp_log10):
    """Index of the most stringent threshold that log10 PP passes (looser ones pass too); N_THRESHOLDS if none."""
    if pp_log10 != pp_log10:
        return N_THRESHOLDS
    for i, t in enumerate(THRESHOLDS_LOG10):
        if pp_log10 > t:
            return i
    return N_THRESHOLDS


def metrics(A, C, T_reads):
    G = GENOME_LENGTH
    nan = float("nan")
    return {
        "C_over_T": C / G,
        "C_over_reads": C / T_reads if T_reads else nan,
        "A_over_C": A / C if C else nan,
        "errors_per_10k_called": (1 - A / C) * 1e4 if C else nan,
        "errors_per_10k_genome": (C - A) / G * 1e4,
        "wrong_bases_per_genome": C - A,
        "A_over_T_reads": (A + N_SCORE * (T_reads - C)) / T_reads if T_reads else nan,
        "A_over_T_genome": (A + N_SCORE * (G - C)) / G,
    }


def score_unit(root, ds, unit, prefix, rows):
    """rows: [(pos, gt, sa, pp, pp_log10)]. Returns ({method: (metrics or None, status)}, pp_hist, sa_mismatch)."""
    T_reads = len(rows)
    out = {}
    # PP: histogram of [called, correct] by the most stringent threshold passed
    hist_n = [0] * (N_THRESHOLDS + 1)
    hist_a = [0.0] * (N_THRESHOLDS + 1)
    for pos, gt, sa, pp, v in rows:
        k = first_passing(v)
        a, c = compare_nucleotides(pp, gt)
        if c:
            hist_n[k] += 1
            hist_a[k] += a
    cum_n, cum_a, pp_by_t = 0, 0.0, []
    for t in range(N_THRESHOLDS):
        cum_n += hist_n[t]
        cum_a += hist_a[t]
        pp_by_t.append(metrics(cum_a, cum_n, T_reads))
    # SA at every setting
    _, _, placed, settings, _ = DATASETS[ds]
    mismatch = 0
    for s in settings:
        path, status = msa_path(root, ds, unit, prefix, s)
        if status != "msa":
            out[("SA", s)] = (None, status)
            continue
        asm = assembly_on_reference(path)
        A = C = 0.0
        for pos, gt, sa, pp, v in rows:
            b = asm[pos - 1] if pos - 1 < len(asm) else "N"
            if s == placed and b != sa:
                mismatch += 1
            a, c = compare_nucleotides(b, gt) if b in "ACGTRYSWKMBDHVN-" else (0, 0)
            A += a
            C += c
        out[("SA", s)] = (metrics(A, C, T_reads), "ok") if C else (None, "no call at its sites")
    return out, pp_by_t, mismatch


def read_units(path, kind):
    """Yield (label, rows) per sample of a call file whose rows are grouped by sample."""
    seen = set()
    label, rows = None, []
    with open(path, newline="") as fh:
        reader = csv.reader(fh)
        next(reader)
        for row in reader:
            if len(row) != 11:
                continue
            if row[0] != label:
                if label is not None:
                    yield label, rows
                label, rows = row[0], []
                if label in seen:
                    raise ValueError(f"{path}: rows of {label} are not contiguous")
                seen.add(label)
            try:
                v = float(row[10])
            except ValueError:
                v = float("nan")
            rows.append((int(row[1]), row[3].upper(), row[4].upper(), row[7].upper(), v))
    if label is not None:
        yield label, rows


# ---------------------------------------------------------------------------
# Means and output

def mean(vals):
    vals = [v for v in vals if v == v]
    return sum(vals) / len(vals) if vals else float("nan")


def crossover_index(pp_units, sa_units):
    """Most stringent threshold whose mean PP call rate reaches SA's mean call rate (SA at the placed setting)."""
    sa_cr = mean([m["C_over_T"] for m in sa_units])
    if sa_cr != sa_cr:
        return None
    for t in range(N_THRESHOLDS):
        if mean([u[t]["C_over_T"] for u in pp_units]) >= sa_cr:
            return t
    return None


def fmt(x):
    if isinstance(x, float):
        return "" if x != x else f"{x:.10g}"
    return str(x)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    ap.add_argument("--root", required=True, help="run.sh OUT")
    ap.add_argument("--out", required=True)
    ap.add_argument("--datasets", nargs="+", default=list(DATASETS))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    table_rows, unit_rows = [], []
    for ds in args.datasets:
        folder, kind, placed, settings, setting_label = DATASETS[ds]
        path = os.path.join(args.root, folder, MLE_FILE)
        if not os.path.exists(path):
            print(f"{ds}: no {path}, left out", file=sys.stderr)
            continue
        print(f"reading {path} ...", file=sys.stderr)
        # (group, depth) -> {"pp": [pp_by_t per unit], "sa": {setting: [(metrics, status)]}}
        cells, mismatches, n_units = {}, 0, 0
        for label, rows in read_units(path, kind):
            parsed = parse_label(label, kind)
            if parsed is None or parsed[3] not in DEPTHS:
                continue
            unit, prefix, group, depth = parsed
            res, pp_by_t, mm = score_unit(args.root, ds, unit, prefix, rows)
            mismatches += mm
            n_units += 1
            cell = cells.setdefault((group, depth), {"pp": [], "sa": {s: [] for s in settings}})
            cell["pp"].append(pp_by_t)
            for s in settings:
                m, status = res[("SA", s)]
                cell["sa"][s].append((m, status))
                unit_rows.append([ds, group, depth, prefix, f"SA {setting_label} {s}", status, len(rows)]
                                 + [fmt(m[k]) if m else "" for k in METRICS])
            for name, t in (("PP threshold 0", ZERO_IDX), ("PP threshold 1-1e-5", REC_IDX)):
                unit_rows.append([ds, group, depth, prefix, name, "ok", len(rows)] + [fmt(pp_by_t[t][k]) for k in METRICS])
        print(f"{ds}: {n_units} units with calls at the six depths; SA at the placed setting differing from the "
              f"call file's SA column at {mismatches} sites", file=sys.stderr)

        for (group, depth) in sorted(cells, key=lambda k: (k[0], float(k[1]))):
            cell = cells[(group, depth)]
            name = ds if group == "-" else f"{ds} {group}"
            n = len(cell["pp"])
            for s in settings:
                got = cell["sa"][s]
                ok = [m for m, st in got if m]
                left = [st for m, st in got if not m]
                cr0 = mean([m["C_over_T"] for m in ok] + [0.0] * len(left))
                table_rows.append([name, depth, f"SA {setting_label} {s}" + (" (placed)" if s == placed else ""),
                                   "", n, len(ok), len(left), sum(st == "missing" for st in left), fmt(cr0)]
                                  + [fmt(mean([m[k] for m in ok])) for k in METRICS])
            placed_ok = [m for m, st in cell["sa"][placed] if m]
            cx = crossover_index(cell["pp"], placed_ok)
            pp_rows = [("PP, no threshold", ZERO_IDX), ("PP, recommended", REC_IDX)]
            if cx is not None:
                pp_rows.append(("PP, call-rate crossover with SA", cx))
            for label, t in pp_rows:
                table_rows.append([name, depth, label, f"{THRESHOLDS[t]:.10g}", n, n, 0, 0,
                                   fmt(mean([u[t]["C_over_T"] for u in cell["pp"]]))]
                                  + [fmt(mean([u[t][k] for u in cell["pp"]])) for k in METRICS])

    head = ["dataset", "depth", "method", "pp_threshold", "units", "units_in_mean", "units_left_out",
            "of_which_missing", "C_over_T_left_out_as_0"] + METRICS
    with open(os.path.join(args.out, "scoring_table.tsv"), "w") as fh:
        fh.write("\t".join(head) + "\n")
        fh.writelines("\t".join(map(str, r)) + "\n" for r in table_rows)
    with open(os.path.join(args.out, "scoring_units.tsv"), "w") as fh:
        fh.write("\t".join(["dataset", "group", "depth", "prefix", "method", "status", "T_reads"] + METRICS) + "\n")
        fh.writelines("\t".join(map(str, r)) + "\n" for r in unit_rows)

    # the two comparisons the replies rest on, real Illumina at 1x
    idx = {(r[0], r[1], r[2]): r for r in table_rows}
    col = {k: head.index(k) for k in head}
    sa = idx.get(("real", "1", "SA min_coverage 3 (placed)"))
    rec = idx.get(("real", "1", "PP, recommended"))
    zero = idx.get(("real", "1", "PP, no threshold"))
    if sa and rec and zero:
        g = lambda r, k: r[col[k]]
        print(f"real 1x, A/T over sites with reads: PP recommended {g(rec, 'A_over_T_reads')}, "
              f"SA {g(sa, 'A_over_T_reads')} (R1.27)")
        print(f"real 1x: PP no threshold vs recommended: A/T_reads {g(zero, 'A_over_T_reads')} vs "
              f"{g(rec, 'A_over_T_reads')}; wrong bases per genome {g(zero, 'wrong_bases_per_genome')} vs "
              f"{g(rec, 'wrong_bases_per_genome')}; A/C {g(zero, 'A_over_C')} vs {g(rec, 'A_over_C')} (R1.6)")
    print(f"  {os.path.join(args.out, 'scoring_table.tsv')}\n  {os.path.join(args.out, 'scoring_units.tsv')}")


if __name__ == "__main__":
    main()
