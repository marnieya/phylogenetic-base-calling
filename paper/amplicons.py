"""
Amplicons of a tiled primer scheme (ARTIC primer BED files), in reference
(Wuhan-Hu-1, MN908947.3) coordinates. Standard library only.

BED columns: chrom, start (0-based), end (exclusive), name, pool, strand
[, sequence]. Names are <prefix>_<amplicon>_<LEFT|RIGHT>[_alt<k>] (ARTIC v2:
nCoV-2019_1_LEFT, nCoV-2019_18_LEFT_alt2; v5.3.2: SARS-CoV-2_1_LEFT). An
alternative primer is folded into its amplicon: the primer region spans all of
that side's primers.

For each amplicon (positions 1-based, inclusive):
- insert: between the primers, from the base after the left primer(s) to the
  base before the right primer(s)
- unique part: the insert's positions that no other amplicon's insert covers,
  so every such site belongs to exactly one amplicon (for per-amplicon
  summaries that should not count overlap sites twice). Stored as the first
  and last such position; tiling overlaps sit at the insert's ends, so the
  unique part is one contiguous stretch.
"""

import re
from collections import namedtuple

Amplicon = namedtuple("Amplicon", "number pool insert_start insert_end unique_start unique_end")

_NAME_RE = re.compile(r"_(\d+)_(LEFT|RIGHT)(?:_alt\d*)?$")


def read_scheme(bed_path):
    """Amplicons of a primer BED, ordered by amplicon number."""
    sides = {}  # number -> {"pool", "LEFT": [start, end], "RIGHT": [start, end]}
    with open(bed_path) as f:
        for n, line in enumerate(f, start=1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 6:
                raise ValueError(f"{bed_path}, line {n}: expected at least 6 tab-separated columns")
            m = _NAME_RE.search(c[3])
            if not m:
                raise ValueError(f"{bed_path}, line {n}: primer name {c[3]!r} is not <prefix>_<n>_LEFT|RIGHT[_alt]")
            number, side = int(m.group(1)), m.group(2)
            start, end = int(c[1]), int(c[2])
            m_pool = re.search(r"(\d+)$", c[4])  # "1", or "nCoV-2019_1" -> "1"
            pool = m_pool.group(1) if m_pool else c[4]
            a = sides.setdefault(number, {"pool": pool})
            if side in a:
                a[side] = [min(a[side][0], start), max(a[side][1], end)]
            else:
                a[side] = [start, end]
    inserts = {}
    for number, a in sides.items():
        if "LEFT" not in a or "RIGHT" not in a:
            raise ValueError(f"{bed_path}: amplicon {number} lacks a LEFT or RIGHT primer")
        # 0-based half-open primer [start, end) -> 1-based insert: left end + 1 .. right start
        inserts[number] = (a["LEFT"][1] + 1, a["RIGHT"][0])
    amplicons = []
    for number in sorted(inserts):
        s, e = inserts[number]
        others = [(os_, oe) for k, (os_, oe) in inserts.items() if k != number and os_ <= e and oe >= s]
        unique = [p for p in range(s, e + 1) if not any(os_ <= p <= oe for os_, oe in others)]
        if unique and unique[-1] - unique[0] + 1 != len(unique):
            raise ValueError(f"{bed_path}: the unique part of amplicon {number} is not one stretch")
        us, ue = (unique[0], unique[-1]) if unique else (None, None)
        amplicons.append(Amplicon(number, sides[number]["pool"], s, e, us, ue))
    return amplicons


def read_scheme_map(paths):
    """{Run: primer BED file name} from sample sheets with columns Run and primer_scheme
    (the 2026 subsample sheet, resubsample_runs.csv). Later sheets override earlier ones."""
    import csv
    scheme = {}
    for path in paths:
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                run, bed = (row.get("Run") or "").strip(), (row.get("primer_scheme") or "").strip()
                if run and bed:
                    scheme[run] = bed
    return scheme
