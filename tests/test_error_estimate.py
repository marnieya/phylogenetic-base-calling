"""Builds error_estimate and checks it on generated data (skipped without a C compiler)."""

import random
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from phylobc.priors import format_priors

REPO = Path(__file__).resolve().parent.parent
SOURCE = REPO / "src" / "error_estimate" / "error_estimate.c"
CC = shutil.which("cc") or shutil.which("gcc")
pytestmark = pytest.mark.skipif(CC is None, reason="needs a C compiler")

REF = "ACGT" * 10


@pytest.fixture(scope="module")
def binary(tmp_path_factory):
    out = tmp_path_factory.mktemp("build") / "error_estimate"
    subprocess.run([CC, "-O2", "-o", str(out), str(SOURCE), "-lm"], check=True)
    return out


def _inputs(tmp_path):
    rng = random.Random(1)
    raw = tmp_path / "raw.txt"
    rows = []
    for base in REF:
        p = [0.01] * 4
        p["ACGT".index(base)] = 0.97
        rows.append("\t".join(f"{x:.6f}" for x in p))
    raw.write_text("\n".join(rows) + "\n")
    pp = tmp_path / "s.PP.txt"
    format_priors(raw, pp)
    pileup = tmp_path / "s_piledup.txt"
    with open(pileup, "w") as f:
        for pos, base in enumerate(REF, start=1):
            reads = "".join(rng.choice(".,") if rng.random() > 0.1 else rng.choice("ACGTacgt") for _ in range(20))
            f.write(f"ref\t{pos}\t{base}\t{len(reads)}\t^I{reads}$\t{'I' * len(reads)}\n")
    return pp, pileup


def test_corrected_priors(binary, tmp_path):
    pp, pileup = _inputs(tmp_path)
    out = tmp_path / "corrected.s.PP.txt"
    result = subprocess.run([str(binary), str(pp), str(pileup), "--output", str(out)],
                            capture_output=True, text=True, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    eps = float(re.search(r"Optimal epsilon \(e\): (\S+)", result.stdout).group(1))
    assert 0.0 <= eps <= 10.0

    lines = out.read_text().splitlines()
    assert lines[0] == "position\tPP_A\tPP_C\tPP_G\tPP_T"
    prior_rows = pp.read_text().splitlines()[1:]
    assert len(lines) - 1 == len(prior_rows) == len(REF)
    for got, prior in zip(lines[1:], prior_rows):
        g = got.split("\t")
        q = prior.split("\t")
        assert int(g[0]) == int(q[0])  # same positions, in order
        for gv, pv in zip(g[1:], q[1:]):
            assert abs(float(gv) - (float(pv) + eps / 4) / (1 + eps)) < 2e-6


def test_pileup_position_without_prior_fails(binary, tmp_path):
    pp, pileup = _inputs(tmp_path)
    with open(pileup, "a") as f:
        f.write(f"ref\t{len(REF) + 1}\tA\t1\t.\tI\n")
    result = subprocess.run([str(binary), str(pp), str(pileup), "--output", str(tmp_path / "c.txt")],
                            capture_output=True, text=True, cwd=tmp_path)
    assert result.returncode == 1
    assert "not found in PP file" in result.stderr
