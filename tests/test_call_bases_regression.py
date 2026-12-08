"""Regression test for `phylobc call` (formerly scripts/call_bases.py) on real data (runs locally only).

Real sequencing data is not distributed with this repository, so this test
reads its fixture from a local directory named by the environment variable
PHYLOBC_REGRESSION_DATA, and is skipped when that variable is unset. The
directory must look like:

    $PHYLOBC_REGRESSION_DATA/
        inputs/
            <sample>_<sub>_piledup.txt
            <sample>_<sub>_gt_ref_msa.fasta
            tronko_PP/<sample>_<sub>.PP.txt
            tronko_PP/corrected.<sample>_<sub>.PP.txt
        expected/
            <sample>_prob_calls_pr_scaling{MLE,0.001,0.0}_precise.txt

expected/ holds output from the current code (rows only; a header row is
allowed and skipped). When a deliberate
change alters the output, keep the previous expected files under another
name (e.g. expected_preprint-2026/ for the tagged preprint code) and replace
expected/ with the new output. Call columns (sample..PP) must match exactly. The three *_val columns are
log10 values compared with a tight tolerance, so last-digit floating-point
differences across platforms or numpy builds don't fail the test.

Example:
    PHYLOBC_REGRESSION_DATA=/path/to/fixtures/SRR26069290 pytest tests
"""

import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
PHYLOBC_CALL = [sys.executable, "-m", "phylobc", "call"]
# run the package from src/ whether or not it is installed
ENV = {**os.environ, "PYTHONPATH": os.pathsep.join(filter(None, [str(REPO / "src"), os.environ.get("PYTHONPATH")]))}
CONDITIONS = ["MLE", "0.001", "0.0"]
N_CALL_COLS = 8  # sample, pos, n_reads, GT, SA, PR, LL, PP
REL_TOL = 1e-9
ABS_TOL = 1e-12

_DATA = os.environ.get("PHYLOBC_REGRESSION_DATA")
pytestmark = pytest.mark.skipif(
    not _DATA, reason="set PHYLOBC_REGRESSION_DATA to run the real-data regression test"
)


def _fixture_dir() -> Path:
    d = Path(_DATA)
    if not (d / "inputs").is_dir() or not (d / "expected").is_dir():
        pytest.fail(f"{d} must contain inputs/ and expected/ subdirectories")
    return d


def _pileup_name(inputs: Path) -> str:
    pileups = sorted(p.name for p in inputs.glob("*_piledup.txt"))
    if len(pileups) != 1:
        pytest.fail(f"expected exactly one *_piledup.txt in {inputs}, found {pileups}")
    return pileups[0]


def _run_call_bases(workdir: Path, pileup: str) -> None:
    prefix = pileup[: -len("_piledup.txt")]  # <sample>_<sub>
    sample = prefix.split("_sub")[0]
    subprocess.run(
        [*PHYLOBC_CALL,
         "--pileup", str(workdir / pileup),
         "--msa", str(workdir / f"{prefix}_gt_ref_msa.fasta"),
         "--priors", str(workdir / "tronko_PP" / f"{prefix}.PP.txt"),
         "--corrected-priors", str(workdir / "tronko_PP" / f"corrected.{prefix}.PP.txt"),
         "--label", prefix,
         "--out-prefix", str(workdir / f"{sample}_prob_calls")],
        env=ENV,
        check=True,
        cwd=workdir,
    )


HEADER = "sample,pos,n_reads,GT,SA,PR,LL,PP,PR_val,LL_val,PP_val"


def _read_rows(path: Path):
    """Rows of a call file; a header row, if present, is checked and skipped."""
    with open(path) as f:
        lines = [line.rstrip("\n") for line in f]
    if lines and lines[0].startswith("sample,"):
        assert lines[0] == HEADER
        lines = lines[1:]
    return [line.split(",") for line in lines]


def _values_close(a: str, b: str) -> bool:
    fa, fb = float(a), float(b)
    if math.isnan(fa) or math.isnan(fb):
        return math.isnan(fa) and math.isnan(fb)
    if math.isinf(fa) or math.isinf(fb):
        return fa == fb
    return math.isclose(fa, fb, rel_tol=REL_TOL, abs_tol=ABS_TOL)


@pytest.fixture(scope="module")
def call_bases_run(tmp_path_factory) -> Path:
    """Run phylobc call once on a copy of the fixture inputs; return the work dir."""
    fixture = _fixture_dir()
    workdir = tmp_path_factory.mktemp("regression_run")
    shutil.copytree(fixture / "inputs", workdir, dirs_exist_ok=True)
    _run_call_bases(workdir, _pileup_name(workdir))
    return workdir


@pytest.mark.parametrize("condition", CONDITIONS)
def test_outputs_match_expected(call_bases_run, condition):
    pattern = f"*_prob_calls_pr_scaling{condition}_precise.txt"
    expected_files = sorted((_fixture_dir() / "expected").glob(pattern))
    assert len(expected_files) == 1, f"expected one {pattern} in expected/"
    expected_path = expected_files[0]
    got = _read_rows(call_bases_run / expected_path.name)
    expected = _read_rows(expected_path)
    assert len(got) == len(expected), f"row count {len(got)} != expected {len(expected)}"

    call_mismatches, value_mismatches = [], []
    for i, (g, e) in enumerate(zip(got, expected)):
        assert len(g) == len(e) == 11, f"row {i}: expected 11 columns, got {len(g)}"
        if g[:N_CALL_COLS] != e[:N_CALL_COLS]:
            call_mismatches.append((i, g, e))
        elif not all(_values_close(a, b) for a, b in zip(g[N_CALL_COLS:], e[N_CALL_COLS:])):
            value_mismatches.append((i, g, e))

    def _fmt(ms):
        return "\n".join(f"  row {i}:\n    got      {g}\n    expected {e}" for i, g, e in ms[:5])

    assert not call_mismatches, (
        f"{len(call_mismatches)} rows with different calls/positions, first few:\n{_fmt(call_mismatches)}"
    )
    assert not value_mismatches, (
        f"{len(value_mismatches)} rows with different PR/LL/PP values, first few:\n{_fmt(value_mismatches)}"
    )
