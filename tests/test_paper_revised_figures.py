"""paper/revised_figures.py: reading and scoring on synthetic call files (no plotting)."""

import math
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "paper"))
import revised_figures as rf  # noqa: E402
from compare_nucleotides import compare_nucleotides  # noqa: E402
from plot_common import GENOME_LENGTH, THRESHOLDS_LOG10, N_THRESHOLDS  # noqa: E402

HEADER = "sample,pos,n_reads,gt,SA,PR,LL,PP,PR_val,LL_val,PP_val\n"


def _rows(label, n, seed):
    rng = random.Random(seed)
    rows = []
    for pos in range(1, n + 1):
        gt = rng.choice("ACGTR")
        sa = rng.choice("ACGTNN")
        pp = rng.choice("ACGTY")
        # log10 PP: exact 0, values near the thresholds, ordinary values, and NaN (no PP base)
        pp_val = rng.choice([0.0, THRESHOLDS_LOG10[rng.randrange(N_THRESHOLDS - 1)],
                             -rng.random() * 1e-6, -rng.random(), float("nan")])
        rows.append(f"{label},{pos},3,{gt},{sa},{pp},{pp},{pp},0,0,{pp_val}\n")
    return rows


def _write(tmp_path, rows, name="calls.txt"):
    p = tmp_path / name
    p.write_text(HEADER + "".join(rows))
    return str(p)


def _reference(rows):
    """The preprint pipeline's per-unit accumulation (roc_sim_data / roc_real_data loops)."""
    sa = [0.0, 0.0]
    thr = [[0.0, 0] for _ in range(N_THRESHOLDS)]
    for r in rows:
        f = r.strip().split(",")
        a, c = compare_nucleotides(f[4], f[3])
        sa[0] += a
        sa[1] += c
        pa, _ = compare_nucleotides(f[7], f[3])
        v = float(f[10])
        for t in range(N_THRESHOLDS):
            if v > THRESHOLDS_LOG10[t]:
                thr[t][0] += pa
                thr[t][1] += 1
    return sa, thr


def test_parse_label():
    assert rf.parse_label("SRR1_sub0.8", "real") == ("SRR1", "-", "sub0.8")
    assert rf.parse_label("ERR4969117", "real") == ("ERR4969117", "-", "full")
    assert rf.parse_label("EPI_ISL_18106665_err_beta0.007.simulated_1x_cov", "sim") == \
        ("EPI_ISL_18106665", "beta0.007", "sub1")
    assert rf.parse_label("EPI_ISL_1_err_artMSv3.simulated_0.8x_cov", "sim") == ("EPI_ISL_1", "artMSv3", "sub0.8")


def test_first_passing_threshold_matches_strict_comparison():
    vals = THRESHOLDS_LOG10[:-1] + [0.0, -1e-17, -0.5, -3.0, float("nan")]
    for v in vals:
        k = rf.first_passing_threshold(v)
        expected = [t for t in range(N_THRESHOLDS) if v > THRESHOLDS_LOG10[t]]
        assert list(range(k, N_THRESHOLDS)) == expected, v


def test_unit_scores_match_reference(tmp_path):
    rows = _rows("SRR1_sub1", 400, 1)
    data = rf.read_calls(_write(tmp_path, rows), "real")
    m = rf.unit_metrics(data[("-", "sub1")]["SRR1"])
    sa, thr = _reference(rows)
    assert math.isclose(m["SA"]["cr"], sa[1] / GENOME_LENGTH)
    assert math.isclose(m["SA"]["acc"], sa[0] / sa[1])
    assert math.isclose(m["SA"]["err_genome"], (sa[1] - sa[0]) / GENOME_LENGTH * 1e4)
    for t in range(N_THRESHOLDS):
        a, n = thr[t]
        assert math.isclose(m["PP"][t]["cr"], n / GENOME_LENGTH)
        if n:
            assert math.isclose(m["PP"][t]["acc"], a / n)
            assert math.isclose(m["PP"][t]["err_called"], (1 - a / n) * 1e4, abs_tol=1e-9)
        else:
            assert math.isnan(m["PP"][t]["acc"])


def test_full_depth_rows_mark_the_unit_only(tmp_path):
    rows = _rows("ONT1", 50, 2) + _rows("ONT1_sub5", 50, 3)
    data = rf.read_calls(_write(tmp_path, rows), "real")
    assert data[("-", "full")] == {"ONT1": None}
    assert set(data[("-", "sub5")]) == {"ONT1"}


def test_means_are_over_units_with_calls(tmp_path):
    rows = _rows("ONT1_sub1", 300, 4) + _rows("ONT2", 20, 5) + _rows("ONT3_sub1", 300, 6)
    data = {"ont": rf.read_calls(_write(tmp_path, rows), "real")}
    series, report = rf.build_series(data, ["ont"], ["sub1"])
    pm = series[0][2]["sub1"]
    one = rf.unit_metrics(data["ont"][("-", "sub1")]["ONT1"])
    three = rf.unit_metrics(data["ont"][("-", "sub1")]["ONT3"])
    # ONT2 has full-depth calls only: it belongs to the dataset but stays out of the 1x means
    assert pm["n_called"] == 2 and report == [("ont", "sub1", 2, 1)]
    for k in ("cr", "acc", "err_called", "err_genome"):
        assert math.isclose(pm["SA"][k], (one["SA"][k] + three["SA"][k]) / 2)
        assert math.isclose(pm["PP"][10][k], (one["PP"][10][k] + three["PP"][10][k]) / 2)


def test_build_series_picks_the_custom_error_rate(tmp_path):
    rows = (_rows("EPI_ISL_1_err_beta0.007.simulated_1x_cov", 100, 7)
            + _rows("EPI_ISL_1_err_beta0.001.simulated_1x_cov", 100, 8))
    data = {"sim_custom": rf.read_calls(_write(tmp_path, rows), "sim")}
    series, report = rf.build_series(data, ["sim_custom"], ["sub1", "sub5"])
    (label, note, means, key), = series
    assert key == "sim_custom" and set(means) == {"sub1"}
    m = rf.unit_metrics(data["sim_custom"][("beta0.007", "sub1")]["EPI_ISL_1"])
    assert math.isclose(means["sub1"]["SA"]["cr"], m["SA"]["cr"])
    assert report == [("sim_custom", "sub1", 1, 0)]


def test_main_without_drawing(tmp_path, monkeypatch):
    root, out = tmp_path / "OUT", tmp_path / "figs"
    files = {
        "real_current": _rows("SRR1_sub1", 60, 9) + _rows("SRR1_sub5", 60, 10) + _rows("SRR1_sub10", 60, 11),
        "real_ont": _rows("ONT1", 40, 12) + _rows("ONT1_sub5", 40, 13) + _rows("ONT2", 40, 14),
        "sim_custom": _rows("EPI_ISL_1_err_beta0.007.simulated_1x_cov", 60, 15),
        "sim_art": _rows("EPI_ISL_1_err_artMSv3.simulated_1x_cov", 60, 16),
    }
    for folder, rows in files.items():
        (root / folder).mkdir(parents=True)
        (root / folder / rf.MLE_FILE).write_text(HEADER + "".join(rows))
    drawn = []
    monkeypatch.setattr(rf, "draw_figure", lambda series, depths, metric, filename, err_scale: drawn.append(
        (os.path.basename(filename), [s[0] for s in series], depths, metric)))
    monkeypatch.setattr(sys, "argv", ["revised_figures.py", "--root", str(root), "--out", str(out)])
    rf.main()
    names = [d[0] for d in drawn]
    assert names == ["revised_sim_sa_pp_1v5.pdf", "revised_newaxis_sim_sa_pp_1v5.pdf",
                     "revised_newaxis_genome_sim_sa_pp_1v5.pdf", "revised_sa_pp_1v5.pdf",
                     "revised_newaxis_sa_pp_1v5.pdf", "revised_newaxis_genome_sa_pp_1v5.pdf",
                     "revised_sa_pp_5v10.pdf"]
    assert (out / "revised_figures_cache.pkl").exists()
    lines = (out / "revised_figures_coords.csv").read_text().splitlines()
    # ONT at 5x: the mean is over ONT1 only (ONT2 has no 5x calls); no ONT panel at 1x
    ont5 = [l for l in lines if l.startswith("sa_pp_1v5,ont,sub5,") and ",SA," in l]
    assert ont5 and ont5[0].split(",")[3] == "1"
    assert not [l for l in lines if l.startswith("sa_pp_1v5,ont,sub1,")]
    # second run reads the cache, not the files
    monkeypatch.setattr(rf, "read_calls", lambda *a: (_ for _ in ()).throw(AssertionError("re-read")))
    rf.main()
