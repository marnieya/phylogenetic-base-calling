"""Shared helpers for the indel-fix impact analysis.

The "old" parser below reproduces, character for character, the read-marker
stripping in call_bases.py at tag `preprint-2026` (62cdc85). The "new" parser
is `strip_read_markers` from the current scripts/call_bases.py.
"""

import importlib.util
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
CALL_BASES_PATH = REPO_ROOT / "scripts" / "call_bases.py"

CONDITIONS = ["MLE", "0.001", "0.0"]  # str(c_name) as used in call file names
CALL_COLUMNS = ["sample", "pos", "n_reads", "GT", "SA", "PR", "LL", "PP",
                "PR_val", "LL_val", "PP_val"]

# --- old (preprint-2026) parser, verbatim regexes and order -----------------
_OLD_P1 = re.compile('-[0-9]+[ACGTNacgtn]+')
_OLD_P2 = re.compile('\\+[0-9]+[ACGTNacgtn*#]+')
_OLD_P3 = re.compile('\\$')
_OLD_P4 = re.compile('\\^.{1}')


def old_strip(match_str):
    return _OLD_P1.sub('', _OLD_P2.sub('', _OLD_P3.sub('', _OLD_P4.sub('', match_str))))


def load_call_bases(path=CALL_BASES_PATH):
    """Import call_bases.py (current version) as a module without running main()."""
    spec = importlib.util.spec_from_file_location("call_bases_current", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sample_label(prefix, prefix_base):
    """The value call_bases writes in the `sample` column for this pileup."""
    return prefix + "_full" if prefix == prefix_base else prefix


def call_file_name(prefix_base, condition):
    return f"{prefix_base}_prob_calls_pr_scaling{condition}_precise.txt"


def iter_call_rows(path):
    """Yield split rows of a call file, skipping header lines."""
    with open(path) as f:
        for line in f:
            if line.startswith("sample,"):
                continue
            row = line.rstrip("\n").split(",")
            if len(row) == len(CALL_COLUMNS):
                yield row
