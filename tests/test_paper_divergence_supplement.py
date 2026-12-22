"""paper/divergence_supplement.py on synthetic call files and scores (drawing stubbed out)."""

import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "paper"))
import divergence_supplement as ds  # noqa: E402

HEADER = "sample,pos,n_reads,GT,SA,PR,LL,PP,PR_val,LL_val,PP_val\n"


def _setup(tmp_path):
    root = tmp_path / "OUT"
    (root / "real_current").mkdir(parents=True)
    (root / "real_ont").mkdir()
    ref = tmp_path / "ref.fa"
    ref.write_text(">ref\nACGTACGTAC\n")
    # full-depth rows are labelled <run>_full in the real call files. Illumina run R1 differs from the reference at 2 of 4 full-depth sites; subsample rows are ignored
    (root / "real_current" / ds.CALLS).write_text(HEADER + "".join(
        f"{s},{p},5,{g},{g},{g},{g},{g},0,0,0\n" for s, p, g in [
            ("R1_full", 1, "A"), ("R1_full", 2, "T"), ("R1_full", 3, "G"), ("R1_full", 4, "C"),
            ("R1_sub1", 2, "A"), ("R2_full", 1, "A"), ("R2_full", 5, "N")]))
    # ONT run O1 identical to the reference at its sites
    (root / "real_ont" / ds.CALLS).write_text(HEADER + "".join(
        f"{s},{p},5,{g},{g},{g},{g},{g},0,0,0\n" for s, p, g in [("O1", 1, "A"), ("O1", 2, "C")]))   # bare label
    scoring = tmp_path / "scoring_units.tsv"
    rows = [
        ("real", "1", "R1_sub1", "SA min_coverage 3", "ok", "0.999"),
        ("real", "1", "R1_sub1", "PP threshold 1-1e-5", "ok", "0.9995"),
        ("real", "1", "R1_sub1", "SA min_coverage 0", "ok", "0.5"),         # other setting: ignored
        ("real", "5", "R2_sub5", "SA min_coverage 3", "empty", ""),         # no SA calls: left out
        ("real", "5", "R2_sub5", "PP threshold 1-1e-5", "ok", "0.9999"),
        ("ont", "1", "O1_sub1", "SA ARTIC minimum depth 3", "ok", "1"),
        ("ont", "1", "O1_sub1", "PP threshold 1-1e-5", "ok", "0.998"),
    ]
    with open(scoring, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["dataset", "group", "depth", "prefix", "method", "status", "A_over_C"])
        for d, dep, pre, m, st, acc in rows:
            w.writerow([d, "-", dep, pre, m, st, acc])
    return root, ref, scoring


def test_divergence_and_differences(tmp_path, monkeypatch):
    root, ref, scoring = _setup(tmp_path)
    drawn = []
    monkeypatch.setattr(ds, "draw", lambda points, filename: drawn.append(len(points)))
    out = tmp_path / "out"
    ds.main(["--root", str(root), "--ref", str(ref), "--scoring", str(scoring), "--out", str(out)])
    samples = {(r["dataset"], r["run"]): r for r in csv.DictReader(open(out / "divergence_by_sample.csv"))}
    assert samples[("real", "R1")]["sites_differing_from_reference"] == "2"
    assert samples[("real", "R1")]["full_depth_sites"] == "4"
    assert samples[("real", "R2")]["full_depth_sites"] == "1"          # the N site is not counted
    assert samples[("ont", "O1")]["sites_differing_from_reference"] == "0"
    pts = list(csv.DictReader(open(out / "divergence_vs_accuracy.csv")))
    assert [(p["dataset"], p["run"], p["depth"]) for p in pts] == [("real", "R1", "1"), ("ont", "O1", "1")]
    assert abs(float(pts[0]["pp_minus_sa"]) - 0.0005) < 1e-12
    assert abs(float(pts[1]["pp_minus_sa"]) + 0.002) < 1e-12
    assert drawn == [2]
