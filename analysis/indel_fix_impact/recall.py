#!/usr/bin/env python3
"""Re-call selected pileups with the preprint-2026 code and with the fixed code.

Never writes into the original sample directories. For each selected sample
directory, a staging directory is created under <out>/recalls/<version>/,
filled with symlinks to the original inputs (every entry except existing
`*_prob_calls_*` outputs), and call_bases.py is run there. call_bases.py writes
its outputs next to its inputs, so the outputs land in the staging directory.
Afterwards the symlinks are removed and the outputs are renamed with a suffix
saying which code produced them:

  <out>/recalls/preprint2026_rerun/<sample>_files/<id>_prob_calls_pr_scaling<c>_precise__PREPRINT2026_RERUN.txt
  <out>/recalls/revised/<sample>_files/<id>_prob_calls_pr_scaling<c>_precise__REVISED.txt

Before and after running, the size and modification time of every file in the
original sample directories (and any --protect files, e.g. the concatenated
all_calls files) are recorded; the script exits with an error if any changed.

The two code versions are extracted with `git show <ref>:scripts/call_bases.py`
into <out>/code/, and the resolved commits are recorded in <out>/recalls/manifest.json.
"""

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import CALL_COLUMNS, CONDITIONS, REPO_ROOT, call_file_name  # noqa: E402

VERSIONS = [("preprint2026_rerun", "PREPRINT2026_RERUN"), ("revised", "REVISED")]


def git(*args):
    return subprocess.run(["git", "-C", str(REPO_ROOT), *args], check=True,
                          capture_output=True, text=True).stdout


def truthy(v):
    return str(v).strip().lower() == "true"


def as_int(v):
    try:
        return int(v)
    except ValueError:
        return 0


SELECT_KINDS = ("affected", "missing", "all")


def reasons_for(r):
    """Why a scanned pileup would be re-called: 'affected' (a written position is
    parsed differently, or a crash is predicted) and/or 'missing' (callable
    positions, but no rows in at least one original per-sample call file)."""
    out = []
    if as_int(r["diff_written_positions"]) > 0 or truthy(r["predicted_old_crash"]):
        out.append("affected")
    expected = as_int(r["n_written_positions"]) - as_int(r["all_uninformative_written"])
    if expected > 0 and any(as_int(r[f"orig_rows_{c}"]) == 0 for c in CONDITIONS):
        out.append("missing")
    return out


def select_pileups(summary_path, kinds):
    """{sample_dir: [(pileup, label, prefix_base, reasons), ...]} chosen from the scan."""
    chosen = defaultdict(list)
    with open(summary_path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if not truthy(r["in_analysis"]) or r["msa_status"] != "ok":
                continue
            reasons = reasons_for(r)
            if "all" in kinds or any(k in kinds for k in reasons):
                chosen[r["sample_dir"]].append(
                    (r["pileup"], r["label"], r["prefix_base"], "+".join(reasons) or "none"))
    return chosen


def stat_snapshot(sample_dirs, protect):
    snap = {}
    paths = list(protect)
    for d in sample_dirs:
        for root, _dirs, files in os.walk(d):
            # top level and tronko_PP only; that is everything call_bases reads or writes
            if root != d and os.path.basename(root) != "tronko_PP":
                continue
            paths.extend(os.path.join(root, fn) for fn in files)
    for p in paths:
        try:
            st = os.stat(p)
            snap[p] = (st.st_size, st.st_mtime_ns)
        except FileNotFoundError:
            snap[p] = None
    return snap


def write_snapshot(snap, path):
    with open(path, "w") as f:
        f.write("path\tsize\tmtime_ns\n")
        for p, v in sorted(snap.items()):
            f.write(f"{p}\t{'missing' if v is None else v[0]}\t{'missing' if v is None else v[1]}\n")


def stage(sample_dir, stage_dir, prefix_bases, out_root):
    stage_dir.mkdir(parents=True, exist_ok=False)
    for entry in os.listdir(sample_dir):
        if "_prob_calls_" in entry:
            continue
        os.symlink(os.path.join(os.path.abspath(sample_dir), entry), stage_dir / entry)
    header = ",".join(CALL_COLUMNS) + "\n"
    for pb in prefix_bases:
        for c in CONDITIONS:
            out = stage_dir / call_file_name(pb, c)
            # exclusive create: fails if anything (incl. a symlink) is already there
            with open(out, "x") as f:
                f.write(header)
            real = Path(os.path.realpath(out))
            if out_root not in real.parents:
                raise RuntimeError(f"output {out} resolves outside {out_root}: {real}")


def run_sample(version, code_path, python, sample_dir, pileups, out_root):
    stage_dir = out_root / "recalls" / version / os.path.basename(sample_dir.rstrip("/"))
    stage(sample_dir, stage_dir, sorted({it[2] for it in pileups}), out_root)
    rows = []
    for pileup, label, _pb, reasons in pileups:  # sequential: all depths append to the same files
        log = stage_dir / (pileup.replace("_piledup.txt", "") + ".log")
        t0 = time.time()
        with open(log, "w") as lf:
            rc = subprocess.run([python, str(code_path), pileup, str(stage_dir) + "/"],
                                stdout=lf, stderr=subprocess.STDOUT, cwd=stage_dir).returncode
        rows.append({"version": version, "sample_dir": sample_dir, "pileup": pileup,
                     "label": label, "selected_for": reasons, "exit_code": rc, "seconds": round(time.time() - t0, 1),
                     "log": str(log)})
    return stage_dir, rows


def finalize(stage_dir, suffix):
    for entry in stage_dir.iterdir():
        if entry.is_symlink():
            entry.unlink()  # removes the link only, never its target
    for entry in stage_dir.iterdir():
        if "_prob_calls_" in entry.name and entry.name.endswith("_precise.txt"):
            entry.rename(entry.with_name(entry.name[:-len(".txt")] + f"__{suffix}.txt"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scan-dir", required=True, help="dir with pileup_summary.tsv from scan_pileups.py")
    ap.add_argument("--out", required=True, help="impact-analysis output root (must not contain recalls/ yet)")
    ap.add_argument("--select", default="affected,missing",
                    help="comma-separated: affected (a written position parsed differently, or a "
                         "predicted crash), missing (callable but no original rows), all "
                         "(default: %(default)s)")
    ap.add_argument("--before-ref", default="preprint-2026")
    ap.add_argument("--after-ref", default="HEAD")
    ap.add_argument("--python", default=sys.executable, help="python (3.10+, numpy) used to run call_bases.py")
    ap.add_argument("--protect", nargs="*", default=[], help="extra original files to check stay untouched")
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()

    out_root = Path(a.out).resolve()
    recalls = out_root / "recalls"
    if recalls.exists():
        sys.exit(f"{recalls} already exists; call_bases.py appends, so a second run would "
                 "duplicate rows. Choose a new --out or remove that dir first.")
    kinds = set(a.select.split(","))
    if not kinds <= set(SELECT_KINDS):
        ap.error(f"--select must be a comma-separated subset of {SELECT_KINDS}")
    chosen = select_pileups(os.path.join(a.scan_dir, "pileup_summary.tsv"), kinds)
    if not chosen:
        sys.exit("no pileups selected; nothing to re-call")
    for d in chosen:
        if out_root == Path(d).resolve() or Path(d).resolve() in out_root.parents:
            sys.exit(f"--out must not be inside an original sample dir: {d}")

    recalls.mkdir(parents=True)
    code_dir = out_root / "code"
    code_dir.mkdir(exist_ok=True)
    manifest = {"created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "select": a.select, "python": a.python, "versions": {}}
    code_paths = {}
    for (version, _suffix), ref in zip(VERSIONS, [a.before_ref, a.after_ref]):
        sha = git("rev-parse", f"{ref}^{{commit}}").strip()
        p = code_dir / f"call_bases__{version}__{sha[:7]}.py"
        p.write_text(git("show", f"{sha}:scripts/call_bases.py"))
        code_paths[version] = p
        manifest["versions"][version] = {"ref": ref, "commit": sha, "code": str(p)}
    if git("status", "--porcelain", "--", "scripts/call_bases.py").strip():
        manifest["warning"] = "scripts/call_bases.py had uncommitted changes; the committed version was used"
    manifest["n_sample_dirs"] = len(chosen)
    manifest["n_pileups"] = sum(len(v) for v in chosen.values())
    manifest["n_pileups_by_reason"] = dict(Counter(it[3] for v in chosen.values() for it in v))
    (recalls / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    before = stat_snapshot(list(chosen), a.protect)
    write_snapshot(before, recalls / "originals_stat_before.tsv")

    print(f"re-calling {manifest['n_pileups']} pileups in {len(chosen)} sample dirs, "
          f"2 code versions, {a.jobs} jobs; by reason: {manifest['n_pileups_by_reason']}", file=sys.stderr)
    runs, stage_dirs = [], []
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = [(suffix, ex.submit(run_sample, version, code_paths[version], a.python, d, p, out_root))
                for version, suffix in VERSIONS for d, p in chosen.items()]
        for i, (suffix, fut) in enumerate(futs, 1):
            stage_dir, rows = fut.result()
            stage_dirs.append((stage_dir, suffix))
            runs.extend(rows)
            if i % 20 == 0 or i == len(futs):
                print(f"  {i}/{len(futs)} sample dirs done", file=sys.stderr)
    for stage_dir, suffix in stage_dirs:
        finalize(stage_dir, suffix)

    with open(recalls / "runs.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, list(runs[0]), delimiter="\t")
        w.writeheader()
        w.writerows(runs)

    after = stat_snapshot(list(chosen), a.protect)
    write_snapshot(after, recalls / "originals_stat_after.tsv")
    changed = sorted(p for p in set(before) | set(after) if before.get(p) != after.get(p))
    with open(recalls / "originals_untouched_check.txt", "w") as f:
        if changed:
            f.write("FAILED: these original files changed during the re-call:\n")
            f.writelines(p + "\n" for p in changed)
        else:
            f.write(f"OK: all {len(before)} original files unchanged (size and mtime)\n")
    failed = [r for r in runs if r["exit_code"] != 0]
    print(f"done. {len(failed)} of {len(runs)} runs exited non-zero (see recalls/runs.tsv; "
          "each run's output is in its .log next to the call files)", file=sys.stderr)
    if changed:
        sys.exit(f"ERROR: {len(changed)} original files changed; see {recalls}/originals_untouched_check.txt")


if __name__ == "__main__":
    main()
