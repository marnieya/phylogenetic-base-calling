"""paper/revised_figures.py: data and means on a synthetic run.sh OUT folder (drawing stubbed out)."""

import csv
import math
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "paper"))
import revised_figures as rf  # noqa: E402
import scoring_table as st  # noqa: E402
from plot_common import GENOME_LENGTH, THRESHOLDS_LOG10, N_THRESHOLDS  # noqa: E402

HEADER = "sample,pos,n_reads,GT,SA,PR,LL,PP,PR_val,LL_val,PP_val\n"
G = GENOME_LENGTH


def _unit(root, folder, ds, unit, prefix, n, seed, empty=()):
    """Call-file rows for one unit plus an MSA per SA setting (an empty marker for the settings in `empty`)."""
    rng = random.Random(seed)
    gt = "".join(rng.choice("ACGT") for _ in range(n))
    rows, asm_placed = [], []
    for pos in range(1, n + 1):
        sa = rng.choice("ACGTN")
        pp = rng.choice("ACGT")
        v = rng.choice([0.0, -1e-7, -0.3, THRESHOLDS_LOG10[rng.randrange(N_THRESHOLDS - 1)]])
        rows.append(f"{prefix},{pos},3,{gt[pos - 1]},{sa},{pp},{pp},{pp},0,0,{v}\n")
        asm_placed.append(sa)
    _, _, placed, settings, _ = st.DATASETS[ds]
    for s in settings:
        d = (root / folder / f"{unit}_files" if s == placed else
             root / ("real_mincov" if ds == "real" else "ont_mincov" if ds == "ont" else f"sim_mincov/{ds}")
             / f"mincov{s}" / f"{unit}_files")
        d.mkdir(parents=True, exist_ok=True)
        if s in empty:
            (d / f"{prefix}.no_called_bases").write_text("")
            continue
        asm = "".join(asm_placed) if s == placed else "".join(rng.choice("ACGTN") for _ in range(n))
        full = gt + "A" * (G - n)
        (d / f"{prefix}_gt_ref_msa.fasta").write_text(f">gt\n{full}\n>ref\n{full}\n>a\n{asm + 'N' * (G - n)}\n")
    return rows


def _root(tmp_path):
    root = tmp_path / "OUT"
    files = {
        ("real_current", "real"): [("R1", "R1_sub1", 1, ()), ("R1", "R1_sub5", 2, ()), ("R2", "R2_sub1", 3, (0,))],
        ("real_ont", "ont"): [("O1", "O1_sub5", 4, ()), ("O2", "O2_sub5", 5, (1,))],
        ("sim_art", "sim_art"): [("EPI_ISL_1", "EPI_ISL_1_err_artMSv3.simulated_1x_cov", 6, ())],
    }
    for (folder, ds), units in files.items():
        lines = []
        for unit, prefix, seed, empty in units:
            lines += _unit(root, folder, ds, unit, prefix, 40, seed, empty)
        (root / folder).mkdir(parents=True, exist_ok=True)
        (root / folder / st.MLE_FILE).write_text(HEADER + "".join(lines))
    return root


def test_means_leave_out_empty_sa_settings(tmp_path):
    root = _root(tmp_path)
    data = {"real": rf.score_dataset(str(root), "real")}
    pm = rf.panel_means(data["real"][("-", "1")], st.DATASETS["real"][3])
    assert pm["n"] == 2
    m0, n_in, n_out, cr0 = pm["SA"][0]
    assert (n_in, n_out) == (1, 1)          # R2's min_coverage 0 assembly is empty
    r1 = data["real"][("-", "1")]["R1"]["SA"][0]
    assert math.isclose(m0["cr"], r1["cr"]) and math.isclose(cr0, r1["cr"] / 2)
    _, n_in, n_out, _ = pm["SA"][3]
    assert (n_in, n_out) == (2, 0)
    # the placed SA equals the call file's SA column
    with open(root / "real_current" / st.MLE_FILE) as fh:
        rows = [r for r in csv.DictReader(fh) if r["sample"] == "R1_sub1"]
    C = sum(r["SA"] != "N" for r in rows)
    assert math.isclose(data["real"][("-", "1")]["R1"]["SA"][3]["cr"], C / G)


def test_main_without_drawing(tmp_path, monkeypatch):
    root, out = _root(tmp_path), tmp_path / "figs"
    drawn = []
    monkeypatch.setattr(rf, "draw_figure", lambda panels, depths, metric, filename, err_scale: drawn.append(
        (os.path.basename(filename), [p[0] for p in panels], depths, metric)))
    rf.main(["--root", str(root), "--out", str(out)])
    names = [d[0] for d in drawn]
    assert names == [f"revised_{f}_{m}_1v5.pdf" for f in ("real", "sim") for m in ("acc", "err_called", "err_genome")]
    assert drawn[0][1] == ["real", "ont"] and drawn[3][1] == ["sim_art"]   # no GENOMICON-Seq file in this OUT
    lines = list(csv.DictReader(open(out / "revised_figures_coords.csv")))
    ont_sa1 = [r for r in lines if r["dataset"] == "ont" and r["depth"] == "5" and r["method"] == "SA"
               and r["setting_or_threshold"] == "1"][0]
    assert (ont_sa1["n_units_in_mean"], ont_sa1["n_left_out"]) == ("1", "1")
    assert not [r for r in lines if r["dataset"] == "sim_custom"]
    assert (out / "revised_figures_captions.txt").read_text().startswith("revised_real_*_1v5.pdf")
    # second run reads the cache
    monkeypatch.setattr(rf, "score_dataset", lambda *a: (_ for _ in ()).throw(AssertionError("re-read")))
    rf.main(["--root", str(root), "--out", str(out)])
