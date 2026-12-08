"""Unit tests for `phylobc call` (formerly scripts/call_bases.py) on a small synthetic dataset.

Everything here is generated in the test: a 30-base toy genome, its
ground-truth / reference / subsample-assembly alignment, tronko-style prior
files, and a samtools-style pileup in which each covered position is one
read-pileup scenario (see SCENARIOS). No real sequencing data is used.

Expected values do not come from running phylobc. They come from an
independent calculation (`_oracle`): per-read likelihoods from base
qualities, the prior scaling (p + c/4) / (sum(p) + c), and the posterior
computed in log10 space. Call columns must match exactly and the log10 value
columns must agree within a tolerance.

Scenarios that currently fail because of a known issue are marked
xfail(strict=True), so that fixing the issue makes them flip to an
unexpected pass, prompting the marker's removal.
"""

import math
import os
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import pytest

REPO = Path(__file__).resolve().parent.parent
PHYLOBC_CALL = [sys.executable, "-m", "phylobc", "call"]
# run the package from src/ whether or not it is installed
ENV = {**os.environ, "PYTHONPATH": os.pathsep.join(filter(None, [str(REPO / "src"), os.environ.get("PYTHONPATH")]))}

SAMPLE = "SRRSYNTH"
SUBSAMPLE = f"{SAMPLE}_sub1"
BASES = "ACGT"
REF = "ACGTACGTACGTACGTACGTACGTACGTAC"  # 30 bases, no alignment gaps
CONDITIONS = ["MLE", "0.001", "0.0"]
HEADER = "sample,pos,n_reads,GT,SA,PR,LL,PP,PR_val,LL_val,PP_val"

# Default priors: the "uncorrected" file puts 0.55 on the reference base,
# the "corrected" (MLE) file 0.85, so reads have to overcome a prior that
# favours the reference wherever the truth differs from it.
CONST_PRIOR_REF, CONST_PRIOR_OTHER = 0.55, 0.15
MLE_PRIOR_REF, MLE_PRIOR_OTHER = 0.85, 0.05

Q40, Q0 = "I", "!"

REL_TOL = 1e-6
ABS_TOL = 1e-9


@dataclass
class Scenario:
    pos: int
    bases: str  # pileup read-bases column
    quals: str  # pileup base-quality column, one character per read
    note: str
    gt: Optional[str] = None  # ground-truth base, if different from REF
    sa: Optional[str] = None  # subsample-assembly base, if different from gt
    const_prior: Optional[List[float]] = None  # overrides for this position
    mle_prior: Optional[List[float]] = None
    expect_row: bool = True  # whether phylobc call should write this position
    known_issue: Optional[str] = None


SCENARIOS = [
    Scenario(2, "." * 10, Q40 * 10, "forward-strand matches"),
    Scenario(3, "....." + ",,,,,", Q40 * 10, "matches on both strands"),
    Scenario(4, "A" * 8 + "..", Q40 * 10, "forward mismatches outvote the reference prior", gt="A"),
    Scenario(5, "c" * 8 + ",,", Q40 * 10, "reverse-strand (lowercase) mismatches", gt="C"),
    Scenario(
        6,
        "^I.^!,.$,$^-.^+,^^.^$,",
        Q40 * 8,
        "read start (^ + mapping quality, incl. the characters - + ^ $) and read end ($) markers",
    ),
    Scenario(7, "..+2AG..", Q40 * 4, "insertion followed by a match"),
    Scenario(
        8,
        ".+2AGt..",
        Q40 * 4,
        "insertion followed by a read whose base is a letter",
    ),
    Scenario(9, ".-1C..", Q40 * 3, "deletion annotation followed by a match"),
    Scenario(
        10,
        ".-1Gg..",
        Q40 * 4,
        "deletion annotation followed by a read whose base is a letter",
    ),
    Scenario(11, "**....", Q40 * 6, "deletion placeholders (*) are uninformative"),
    Scenario(12, "****", Q40 * 4, "only deletion placeholders, assembly has a gap: no call", sa="-", expect_row=False),
    Scenario(13, "****", Q40 * 4, "only deletion placeholders, no assembly gap: posterior = prior"),
    Scenario(14, "...AAA", Q40 * 3 + Q0 * 3, "Q0 mismatches carry no weight for their base"),
    Scenario(15, ".....N", Q40 * 6, "uppercase N read is uninformative"),
    Scenario(
        17,
        "." * 450 + "C" * 350,
        Q40 * 800,
        "deep pileup: every per-base likelihood underflows, forcing the log-space branch",
    ),
    Scenario(
        18,
        "A" * 10,
        Q40 * 10,
        "zero prior on the observed base: only pr_scaling > 0 lets the reads win",
        gt="A",
        const_prior=[0.0, 1.0, 0.0, 0.0],
        mle_prior=[0.0, 1.0, 0.0, 0.0],
    ),
    Scenario(19, "....", Q40 * 4, "ground truth is N: position excluded", gt="N", expect_row=False),
]


# ---------------------------------------------------------------------------
# Building and running the synthetic dataset


def _sequences(scenarios):
    gt, sa = list(REF), list(REF)
    for s in scenarios:
        if s.gt is not None:
            gt[s.pos - 1] = s.gt
            sa[s.pos - 1] = s.gt
        if s.sa is not None:
            sa[s.pos - 1] = s.sa
    return "".join(gt), "".join(sa)


def _default_prior(pos: int, ref_p: float, other_p: float) -> List[float]:
    return [ref_p if b == REF[pos - 1] else other_p for b in BASES]


def _priors(scenarios, mle: bool) -> Dict[int, List[float]]:
    ref_p, other_p = (MLE_PRIOR_REF, MLE_PRIOR_OTHER) if mle else (CONST_PRIOR_REF, CONST_PRIOR_OTHER)
    priors = {p: _default_prior(p, ref_p, other_p) for p in range(1, len(REF) + 1)}
    for s in scenarios:
        override = s.mle_prior if mle else s.const_prior
        if override is not None:
            priors[s.pos] = override
    return priors


def _write_inputs(workdir: Path, scenarios) -> str:
    gt, sa = _sequences(scenarios)
    (workdir / f"{SUBSAMPLE}_gt_ref_msa.fasta").write_text(
        f">{SAMPLE}\n{gt}\n>Wuhan-Hu-1\n{REF}\n>{SUBSAMPLE}\n{sa}\n"
    )
    pp_dir = workdir / "tronko_PP"
    pp_dir.mkdir()
    for mle, name in [(False, f"{SUBSAMPLE}.PP.txt"), (True, f"corrected.{SUBSAMPLE}.PP.txt")]:
        lines = ["position\tPP_A\tPP_C\tPP_G\tPP_T"]
        for pos, p in sorted(_priors(scenarios, mle).items()):
            lines.append(f"{pos:4d}\t" + "\t".join(f"{x:.6f}" for x in p))
        (pp_dir / name).write_text("\n".join(lines) + "\n")
    pileup = f"{SUBSAMPLE}_piledup.txt"
    with open(workdir / pileup, "w") as f:
        for s in sorted(scenarios, key=lambda s: s.pos):
            f.write(f"synthetic\t{s.pos}\t{REF[s.pos - 1]}\t{len(s.quals)}\t{s.bases}\t{s.quals}\n")
    return pileup


def _call_args(workdir: Path, pileup: str, msa: Optional[str] = None, label: str = SUBSAMPLE) -> List[str]:
    return [
        "--pileup", str(workdir / pileup),
        "--msa", str(workdir / (msa or f"{SUBSAMPLE}_gt_ref_msa.fasta")),
        "--priors", str(workdir / "tronko_PP" / f"{SUBSAMPLE}.PP.txt"),
        "--corrected-priors", str(workdir / "tronko_PP" / f"corrected.{SUBSAMPLE}.PP.txt"),
        "--label", label,
        "--out-prefix", str(workdir / f"{SAMPLE}_prob_calls"),
    ]


def _run(workdir: Path, pileup: str, extra: Optional[List[str]] = None, **kw) -> subprocess.CompletedProcess:
    return subprocess.run(
        [*PHYLOBC_CALL, *_call_args(workdir, pileup, **kw), *(extra or [])],
        env=ENV,
        cwd=workdir,
        capture_output=True,
        text=True,
    )


def _output_path(workdir: Path, condition: str) -> Path:
    return workdir / f"{SAMPLE}_prob_calls_pr_scaling{condition}_precise.txt"


def _read_output(workdir: Path, condition: str) -> List[List[str]]:
    with open(_output_path(workdir, condition)) as f:
        assert f.readline().rstrip("\n") == HEADER
        return [line.rstrip("\n").split(",") for line in f]


def _rows_by_pos(workdir: Path, condition: str) -> Dict[int, List[str]]:
    rows = {}
    for row in _read_output(workdir, condition):
        pos = int(row[1])
        assert pos not in rows, f"position {pos} written twice"
        rows[pos] = row
    return rows


@pytest.fixture(scope="module")
def main_run(tmp_path_factory) -> Path:
    workdir = tmp_path_factory.mktemp("synthetic")
    result = _run(workdir, _write_inputs(workdir, SCENARIOS))
    assert result.returncode == 0, f"phylobc call failed:\n{result.stderr}"
    return workdir


# ---------------------------------------------------------------------------
# Independent expected values


def _parse_reads(bases: str) -> List[str]:
    """Per-read base characters, consuming ^X, $, and +N/-N plus exactly N bases."""
    reads, i = [], 0
    while i < len(bases):
        c = bases[i]
        if c == "^":
            i += 2
        elif c == "$":
            i += 1
        elif c in "+-":
            j = i + 1
            while bases[j].isdigit():
                j += 1
            i = j + int(bases[i + 1 : j])
        else:
            reads.append(c)
            i += 1
    return reads


def _log10(x: float) -> float:
    return -math.inf if x == 0 else math.log10(x)


def _normalize_log10(values: List[float]) -> List[float]:
    m = max(values)
    total = sum(10 ** (v - m) for v in values if v != -math.inf)
    return [v - m - math.log10(total) for v in values]


def _oracle(s: Scenario, condition: str) -> dict:
    ref = REF[s.pos - 1]
    reads = _parse_reads(s.bases)
    assert len(reads) == len(s.quals), f"scenario at {s.pos} is malformed"

    # log10 likelihood of each candidate base, summed over informative reads
    ll = [0.0] * 4
    for read, q in zip(reads, s.quals):
        base = ref if read in ".," else read.upper()
        if base not in BASES:  # '*' and 'N' carry no information
            continue
        e = 10 ** (-(ord(q) - 33) / 10)
        for b in range(4):
            ll[b] += _log10(1 - e if BASES[b] == base else e / 3)

    mle = condition == "MLE"
    prior = (s.mle_prior if mle else s.const_prior) or _default_prior(
        s.pos, *((MLE_PRIOR_REF, MLE_PRIOR_OTHER) if mle else (CONST_PRIOR_REF, CONST_PRIOR_OTHER))
    )
    c = 0.0 if mle else float(condition)
    pr = [(p + c / 4) / (sum(prior) + c) for p in prior]
    log_pr = [_log10(p) for p in pr]
    log_pp = _normalize_log10([a + b for a, b in zip(log_pr, ll)])

    def best(v):
        i = max(range(4), key=lambda k: v[k])
        return BASES[i], v[i], sum(1 for x in v if x == v[i]) > 1

    pr_call, pr_val, _ = best(log_pr)
    ll_call, ll_val, ll_tied = best(ll)
    pp_call, pp_val, _ = best(log_pp)
    return dict(
        n_reads=len(reads),
        PR=pr_call, PR_val=pr_val,
        LL=ll_call, LL_val=ll_val, LL_tied=ll_tied,
        PP=pp_call, PP_val=pp_val,
    )


def _close(got: str, want: float) -> bool:
    g = float(got)
    if math.isinf(want) or math.isinf(g):
        return g == want
    return math.isclose(g, want, rel_tol=REL_TOL, abs_tol=ABS_TOL)


# ---------------------------------------------------------------------------
# Tests


def _scenario_params():
    params = []
    for s in SCENARIOS:
        for cond in CONDITIONS:
            marks = [pytest.mark.xfail(strict=True, reason=s.known_issue)] if s.known_issue else []
            params.append(pytest.param(s, cond, id=f"pos{s.pos}-{cond}", marks=marks))
    return params


@pytest.mark.parametrize("scenario,condition", _scenario_params())
def test_scenario(main_run, scenario, condition):
    rows = _rows_by_pos(main_run, condition)
    if not scenario.expect_row:
        assert scenario.pos not in rows, f"{scenario.note}: expected no output row"
        return
    assert scenario.pos in rows, f"{scenario.note}: no output row"

    sample, _, n_reads, gt, sa, pr, ll, pp, pr_val, ll_val, pp_val = rows[scenario.pos]
    gt_seq, sa_seq = _sequences(SCENARIOS)
    want = _oracle(scenario, condition)

    assert sample == SUBSAMPLE
    assert gt == gt_seq[scenario.pos - 1]
    assert sa == sa_seq[scenario.pos - 1]
    assert int(n_reads) == want["n_reads"], f"{scenario.note}: read count"
    assert pr == want["PR"] and _close(pr_val, want["PR_val"]), f"{scenario.note}: PR {pr},{pr_val} vs {want}"
    assert pp == want["PP"] and _close(pp_val, want["PP_val"]), f"{scenario.note}: PP {pp},{pp_val} vs {want}"
    if not want["LL_tied"]:
        assert ll == want["LL"] and _close(ll_val, want["LL_val"]), f"{scenario.note}: LL {ll},{ll_val} vs {want}"


def test_positions_without_reads_are_not_written(main_run):
    covered = {s.pos for s in SCENARIOS if s.expect_row}
    for cond in CONDITIONS:
        assert set(_rows_by_pos(main_run, cond)) == covered


def test_lowercase_n_read_is_uninformative(tmp_path):
    """A reverse-strand N ('n') should be ignored, like an uppercase 'N'."""
    s = Scenario(16, ".....n", Q40 * 6, "lowercase n read")
    result = _run(tmp_path, _write_inputs(tmp_path, [s]))
    assert result.returncode == 0, f"phylobc call failed:\n{result.stderr[-2000:]}"
    row = _rows_by_pos(tmp_path, "MLE")[16]
    want = _oracle(s, "MLE")
    assert int(row[2]) == want["n_reads"]
    assert row[7] == want["PP"] and _close(row[10], want["PP_val"])


def test_rerun_does_not_duplicate_rows(tmp_path):
    pileup = _write_inputs(tmp_path, SCENARIOS)
    assert _run(tmp_path, pileup).returncode == 0
    first = _output_path(tmp_path, "MLE").read_text()
    assert _run(tmp_path, pileup).returncode == 0
    assert _output_path(tmp_path, "MLE").read_text() == first
    assert not list(tmp_path.glob("*.tmp")), "temporary files left behind"


def test_full_depth_msa_uses_ground_truth_as_assembly(tmp_path):
    """A 2-record indexing MSA (full depth): the SA column is the ground truth."""
    pileup = _write_inputs(tmp_path, SCENARIOS)
    lines = (tmp_path / f"{SUBSAMPLE}_gt_ref_msa.fasta").read_text().splitlines()
    (tmp_path / f"{SAMPLE}_pwise_msa.fasta").write_text("\n".join(lines[:4]) + "\n")
    result = _run(tmp_path, pileup, msa=f"{SAMPLE}_pwise_msa.fasta", label=f"{SAMPLE}_full")
    assert result.returncode == 0, result.stderr[-2000:]
    rows = _read_output(tmp_path, "MLE")
    assert rows
    assert all(r[0] == f"{SAMPLE}_full" and r[3] == r[4] for r in rows)


@pytest.mark.parametrize("name", [
    f"{SUBSAMPLE}_gt_ref_msa.fasta",                               # real subsample
    "EPI_ISL_1_err_beta0.001.simulated_1x_cov_gt_ref_msa.fasta",  # simulated subsample
    f"{SUBSAMPLE}_pwise_msa.fasta",                                # "sub" in the sample name
])
def test_two_record_msa_named_as_subsample_is_rejected(tmp_path, name):
    """A subsample MSA without the subsample assembly must not be read as full depth."""
    pileup = _write_inputs(tmp_path, SCENARIOS)
    lines = (tmp_path / f"{SUBSAMPLE}_gt_ref_msa.fasta").read_text().splitlines()
    (tmp_path / name).write_text("\n".join(lines[:4]) + "\n")
    result = _run(tmp_path, pileup, msa=name)
    assert result.returncode != 0
    assert "subsample assembly is probably missing" in result.stderr
    assert not _output_path(tmp_path, "MLE").exists()


def test_conditions_subset_writes_only_those_files(tmp_path):
    pileup = _write_inputs(tmp_path, SCENARIOS)
    result = _run(tmp_path, pileup, extra=["--conditions", "0.0"])
    assert result.returncode == 0, result.stderr[-2000:]
    assert _output_path(tmp_path, "0.0").exists()
    assert not _output_path(tmp_path, "MLE").exists()
    assert not _output_path(tmp_path, "0.001").exists()


def test_mle_requires_corrected_priors(tmp_path):
    pileup = _write_inputs(tmp_path, SCENARIOS)
    args = _call_args(tmp_path, pileup)
    i = args.index("--corrected-priors")
    del args[i:i + 2]
    result = subprocess.run([*PHYLOBC_CALL, *args], env=ENV, capture_output=True, text=True)
    assert result.returncode != 0 and "--corrected-priors" in result.stderr


def test_msa_with_wrong_record_count_is_rejected(tmp_path):
    pileup = _write_inputs(tmp_path, SCENARIOS)
    (tmp_path / "one_record.fasta").write_text(">only\nACGT\n")
    result = _run(tmp_path, pileup, msa="one_record.fasta")
    assert result.returncode != 0 and "2 or 3 records" in result.stderr
