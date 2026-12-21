"""paper/scoring_table.py (analysis request Q2) on a small synthetic run.sh OUT folder."""

import csv
import math
import os
import random
import subprocess
import sys

from pytest import approx

PAPER = os.path.join(os.path.dirname(__file__), "..", "paper")
sys.path.insert(0, PAPER)
import scoring_table as st  # noqa: E402
from plot_common import GENOME_LENGTH, THRESHOLDS, THRESHOLDS_LOG10, N_THRESHOLDS  # noqa: E402

HEADER = "sample,pos,n_reads,GT,SA,PR,LL,PP,PR_val,LL_val,PP_val\n"
G = GENOME_LENGTH


def _msa(path, gt, ref, asm):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f">gt\n{gt}\n>ref\n{ref}\n>asm\n{asm}\n")


def _setup(tmp_path):
    """One real run (R1) at 1x, sites with reads at reference positions 1-4; reference has a gap column after pos 2.

    MSA columns:  gt  A C - G T     ref A C A G T  -> reference positions 1..5 (the '-' in gt is a deletion column)
    Here the ref has no gap, so assemblies map 1:1; the gap test is the asm of min_coverage 1 below.
    """
    root = tmp_path / "out"
    rows = [
        # pos, GT, SA (placed, min_coverage 3), PP base, log10 PP
        (1, "A", "A", "A", 0.0),        # passes every threshold
        (2, "C", "N", "C", -1e-6),      # passes 1-1e-5? log10(1-1e-5) = -4.34e-6 -> -1e-6 > -4.34e-6: yes
        (3, "G", "T", "T", -0.5),       # wrong PP, passes only loose thresholds
        (4, "T", "N", "N", float("nan")),  # no PP base
    ]
    lines = [f"R1_sub1,{p},3,{g},{s},{pp},{pp},{pp},0,0,{v}\n" for p, g, s, pp, v in rows]
    (root / "real_current").mkdir(parents=True)
    (root / "real_current" / st.MLE_FILE).write_text(HEADER + "".join(lines))
    gt = "ACGT" + "A" * (G - 4)
    ref = "ACGT" + "A" * (G - 4)
    # placed (3): as in the call file
    _msa(root / "real_current" / "R1_files" / "R1_sub1_gt_ref_msa.fasta", gt, ref, "ANTN" + "N" * (G - 4))
    # min_coverage 2: two right, one wrong
    _msa(root / "real_mincov" / "mincov2" / "R1_files" / "R1_sub1_gt_ref_msa.fasta", gt, ref, "ACTN" + "N" * (G - 4))
    # min_coverage 1: an insertion column (ref '-') before position 3 must be skipped: asm reads A C G T
    _msa(root / "real_mincov" / "mincov1" / "R1_files" / "R1_sub1_gt_ref_msa.fasta",
         "AC-GT" + "A" * (G - 4), "AC-GT" + "A" * (G - 4), "ACAGT" + "N" * (G - 4))
    # min_coverage 0: empty assembly
    d0 = root / "real_mincov" / "mincov0" / "R1_files"
    d0.mkdir(parents=True)
    (d0 / "R1_sub1.no_called_bases").write_text("")
    return root


def _table(out):
    with open(out / "scoring_table.tsv") as fh:
        return {(r["dataset"], r["depth"], r["method"]): r for r in csv.DictReader(fh, delimiter="\t")}


def test_scoring_table_by_hand(tmp_path):
    root = _setup(tmp_path)
    out = tmp_path / "res"
    r = subprocess.run([sys.executable, os.path.join(PAPER, "scoring_table.py"), "--root", str(root),
                        "--out", str(out), "--datasets", "real"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "call file's SA column at 0 sites" in r.stderr
    t = _table(out)

    sa3 = t[("real", "1", "SA min_coverage 3 (placed)")]   # A at 1 (right), T at 3 (wrong)
    assert float(sa3["C_over_T"]) == approx(2 / G)
    assert float(sa3["C_over_reads"]) == approx(2 / 4)
    assert float(sa3["A_over_C"]) == approx(0.5)
    assert float(sa3["A_over_T_reads"]) == approx((1 + 0.25 * 2) / 4)
    assert float(sa3["A_over_T_genome"]) == approx((1 + 0.25 * (G - 2)) / G)

    sa2 = t[("real", "1", "SA min_coverage 2")]
    assert float(sa2["C_over_reads"]) == approx(3 / 4)
    assert float(sa2["A_over_C"]) == approx(2 / 3)
    assert float(sa2["wrong_bases_per_genome"]) == 1
    assert abs(float(sa2["errors_per_10k_genome"]) - 1 / G * 1e4) < 1e-6

    sa1 = t[("real", "1", "SA min_coverage 1")]   # the insertion column is skipped: A C G T, all right
    assert float(sa1["C_over_reads"]) == 1.0 and float(sa1["A_over_C"]) == 1.0

    sa0 = t[("real", "1", "SA min_coverage 0")]
    assert sa0["units_in_mean"] == "0" and sa0["units_left_out"] == "1" and sa0["of_which_missing"] == "0"
    assert float(sa0["C_over_T_left_out_as_0"]) == 0.0 and sa0["A_over_C"] == ""

    zero = t[("real", "1", "PP, no threshold")]   # rows 1-3 called (row 4 has no PP base), one wrong
    assert float(zero["C_over_reads"]) == 3 / 4
    assert float(zero["A_over_C"]) == approx(2 / 3)
    rec = t[("real", "1", "PP, recommended")]     # rows 1-2 pass 1 - 1e-5
    assert float(rec["C_over_reads"]) == 2 / 4 and float(rec["A_over_C"]) == 1.0
    assert float(rec["A_over_T_reads"]) == (2 + 0.25 * 2) / 4
    # the crossover with SA (1 call at the placed setting): the most stringent threshold reaching 1 call
    cx = t[("real", "1", "PP, call-rate crossover with SA")]   # the most stringent threshold with 2 PP calls
    cx_t = float(cx["pp_threshold"])
    assert float(cx["C_over_T"]) == approx(2 / G)
    assert cx_t >= st.RECOMMENDED and all(t <= cx_t or math.log10(t) >= -1e-6 for t in THRESHOLDS if t > 0)

    with open(out / "scoring_units.tsv") as fh:
        units = list(csv.DictReader(fh, delimiter="\t"))
    assert {u["status"] for u in units if u["method"] == "SA min_coverage 0"} == {"empty"}
    assert all(u["T_reads"] == "4" for u in units)


def test_threshold_rule_is_the_strict_comparison():
    """A row passes threshold t when log10 PP > log10 t (the preprint's rule); first_passing gives the first."""
    rng = random.Random(7)
    vals = [0.0, float("nan")] + [THRESHOLDS_LOG10[i] for i in range(N_THRESHOLDS - 1)]
    vals += [-rng.random() * 10 ** -rng.randint(0, 12) for _ in range(500)]
    for v in vals:
        expected = [t for t in range(N_THRESHOLDS) if v > THRESHOLDS_LOG10[t]]
        assert list(range(st.first_passing(v), N_THRESHOLDS)) == expected, v


def test_parse_label():
    assert st.parse_label("SRR1_sub0.8", "real") == ("SRR1", "SRR1_sub0.8", "-", "0.8")
    assert st.parse_label("SRR1_full", "real") is None
    assert st.parse_label("EPI_ISL_1_err_artMSv3.simulated_10x_cov", "sim") == (
        "EPI_ISL_1", "EPI_ISL_1_err_artMSv3.simulated_10x_cov", "artMSv3", "10")
