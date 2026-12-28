#!/usr/bin/env python3
"""Index a GenBank/UShER metadata table into the groups the tree-quality subsets are drawn from.

Reads the metadata (plain, .gz or .zst) once, assigns every record to one group, and writes

  <out>/group_counts.tsv        per group: candidates kept, and how many records the group had
  <out>/candidates_<group>.tsv  id, strain, accession, lineage, clade, date, country  (one file per group)
  <out>/index_report.txt        which columns were used, and why records were dropped

Groups:
  our_<lineage>   the Omicron lineages of our samples, one group each (from --our-lineages)
  omicron_other   Omicron that is not one of those lineages
  alpha, beta, gamma, delta   the pre-Omicron variants of concern
  other           everything else (counted, not kept)

A group with more records than --max-per-group keeps a uniform random sample of them (reservoir sampling,
seeded), never the first ones seen: metadata files are ordered by name or accession, so keeping the first
would quietly choose by country and submitter.

With --pool-ids, only records whose strain or accession appears in that file are kept, so every candidate is
a sequence the pool actually holds, and the id written is the one the pool's FASTA uses.

Column names differ between metadata releases, so they are detected from the header; --show-header prints
the header and exits, and a missing lineage column is an error rather than a wrong answer.

No sequence data is read here: this is metadata only.
"""

import argparse
import csv
import gzip
import io
import os
import random
import re
import subprocess
import sys
from collections import Counter

# Pango lineage patterns of the pre-Omicron variants of concern.
VOC_PATTERNS = {
    "alpha": re.compile(r"^(B\.1\.1\.7|Q)(\.|$)"),
    "beta": re.compile(r"^B\.1\.351(\.|$)"),
    "gamma": re.compile(r"^P\.1(\.|$)"),
    "delta": re.compile(r"^(B\.1\.617\.2|AY)(\.|$)"),
}

# Nextstrain clade prefixes that mean Omicron (21K onwards, plus the recombinants).
OMICRON_CLADE = re.compile(r"^(21[KLM]|2[2-9][A-Z]|recombinant)", re.I)
OMICRON_LINEAGE = re.compile(r"^(BA|BQ|BF|BE|BG|BH|BJ|BK|BL|BM|BN|BR|BS|BU|BV|BW|BY|BZ|"
                             r"C[A-Z]|D[A-Z]|E[A-Z]|F[A-Z]|G[A-Z]|H[A-Z]|J[A-Z]|K[A-Z]|L[A-Z]|"
                             r"M[A-Z]|N[A-Z]|P[A-Z]|Q[A-Z]|R[A-Z]|S[A-Z]|T[A-Z]|U[A-Z]|V[A-Z]|"
                             r"W[A-Z]|X[A-Z]|Y[A-Z]|Z[A-Z])(\.|$)")

CANDIDATES = {
    "strain": ["strain", "name", "Virus name", "seqName"],
    "accession": ["genbank_accession", "accession", "gisaid_epi_isl", "genbank_accession_rev"],
    "lineage": ["pango_lineage", "pangolin_lineage", "Nextclade_pango", "pango_lineage_usher", "lineage"],
    "clade": ["Nextstrain_clade", "Nextstrain_clade_usher", "clade_nextstrain", "clade"],
    "date": ["date", "collection_date", "Collection date"],
    "date_submitted": ["date_submitted", "submission_date", "Submission date", "date_released"],
    "country": ["country", "Country", "location"],
    "length": ["length", "genome_length"],
    "qc": ["QC_overall_status", "qc.overallStatus", "quality"],
    "host": ["host", "Host"],
}

FIELDS = ["id", "strain", "accession", "lineage", "clade", "date", "date_submitted", "country"]


def id_candidates(strain, accession):
    """The names a pool FASTA might use for this record, best first.

    UShER metadata names a sample `strain|accession|date`, while sequence files use the strain or the
    accession alone, with or without a version suffix. Trying each form is what lets the two line up.
    """
    out = []
    for value in (strain, accession):
        if not value:
            continue
        for part in [value] + (value.split("|") if "|" in value else []):
            part = part.strip()
            if not part or part in out:
                continue
            out.append(part)
            stem = part.rsplit(".", 1)[0]
            if stem != part and part.rsplit(".", 1)[-1].isdigit() and stem not in out:
                out.append(stem)
    return out


def opener(path):
    if path.endswith(".zst"):
        p = subprocess.Popen(["zstdcat", path], stdout=subprocess.PIPE)
        return io.TextIOWrapper(p.stdout, errors="replace")
    if path.endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, errors="replace")


MISSING = {"?", "NA", "na", "unknown", "Unknown", "None", "null", "-"}


def pick(header, names):
    lower = {h.lower(): h for h in header}
    for n in names:
        if n.lower() in lower:
            return lower[n.lower()]
    return None


def classify(lineage, clade, our):
    if lineage in our:
        return "our_" + lineage
    for group, pat in VOC_PATTERNS.items():
        if lineage and pat.match(lineage):
            return group
    if (clade and OMICRON_CLADE.match(clade)) or (lineage and OMICRON_LINEAGE.match(lineage)):
        return "omicron_other"
    return "other"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--metadata", required=True)
    p.add_argument("--our-lineages", required=True, help="one Pango lineage per line")
    p.add_argument("--out", required=True)
    p.add_argument("--min-length", type=int, default=29000, help="0 to skip (no length column: skipped anyway)")
    p.add_argument("--max-per-group", type=int, default=50000,
                   help="keep at most this many candidates per group, as a uniform random sample")
    p.add_argument("--seed", type=int, default=1, help="seed of that sample")
    p.add_argument("--pool-ids", help="file of the ids the pool holds, one per line; other records are dropped")
    p.add_argument("--show-header", action="store_true", help="print the metadata header and exit")
    args = p.parse_args()

    fh = opener(args.metadata)
    header_line = fh.readline().rstrip("\n")
    header = header_line.split("\t")
    if args.show_header:
        for i, h in enumerate(header, 1):
            print(f"{i}\t{h}")
        return

    cols = {k: pick(header, v) for k, v in CANDIDATES.items()}
    if not cols["lineage"]:
        sys.exit("no lineage column found. Columns are:\n  " + "\n  ".join(header) +
                 "\nAdd the right name to CANDIDATES['lineage'] in this script.")
    if not cols["strain"] and not cols["accession"]:
        sys.exit("neither a strain nor an accession column found; columns:\n  " + "\n  ".join(header))

    our = {l.strip() for l in open(args.our_lineages) if l.strip() and not l.startswith("#")}
    os.makedirs(args.out, exist_ok=True)

    pool_ids = None
    if args.pool_ids:
        pool_ids = {l.strip().lstrip(">").split()[0] for l in open(args.pool_ids) if l.strip()}
        print(f"pool ids loaded: {len(pool_ids):,}", file=sys.stderr)

    rng = random.Random(args.seed)
    idx = {k: (header.index(v) if v else None) for k, v in cols.items()}
    seen, dropped = Counter(), Counter()
    keep = {}
    total = 0

    for row in csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
        if len(row) < len(header):
            dropped["short_row"] += 1
            continue
        total += 1

        def get(key):
            i = idx[key]
            value = row[i].strip() if i is not None else ""
            # this metadata writes "?" where a value is unknown; an empty string says the same thing
            # without looking like data to a date comparison or a lineage name
            return "" if value in MISSING else value

        lineage, clade = get("lineage"), get("clade")
        if not lineage or lineage in ("?", "Unassigned", "unclassifiable", "None"):
            dropped["no_lineage"] += 1
            continue
        host = get("host")
        if idx["host"] is not None and host and host.lower() not in ("human", "homo sapiens"):
            dropped["non_human"] += 1
            continue
        qc = get("qc")
        if idx["qc"] is not None and qc and qc.lower() in ("bad", "fail", "failed"):
            dropped["qc_bad"] += 1
            continue
        length = get("length")
        if args.min_length and idx["length"] is not None and length.isdigit():
            if int(length) < args.min_length:
                dropped["too_short"] += 1
                continue

        strain, acc = get("strain"), get("accession")
        names = id_candidates(strain, acc)
        if not names:
            dropped["no_name"] += 1
            continue
        if pool_ids is None:
            ident = names[0]
        else:
            ident = next((n for n in names if n in pool_ids), None)
            if ident is None:
                dropped["not_in_pool"] += 1
                continue

        group = classify(lineage, clade, our)
        seen[group] += 1
        if group == "other":
            continue

        record = [ident, strain, acc, lineage, clade, get("date"), get("date_submitted"), get("country")]
        assert len(record) == len(FIELDS), f"record has {len(record)} values for {len(FIELDS)} columns"
        bucket = keep.setdefault(group, [])
        if len(bucket) < args.max_per_group:
            bucket.append(record)
        else:
            j = rng.randrange(seen[group])          # reservoir: keep each record with equal probability
            if j < args.max_per_group:
                bucket[j] = record

    fh.close()

    for group, rows in keep.items():
        with open(os.path.join(args.out, f"candidates_{group}.tsv"), "w", newline="") as out:
            w = csv.writer(out, delimiter="\t", lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(rows)

    with open(os.path.join(args.out, "group_counts.tsv"), "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["group", "candidates", "records_in_group", "sampled"])
        for g in sorted(set(list(keep) + ["other"])):
            kept = len(keep.get(g, []))
            w.writerow([g, kept, seen[g], "yes" if seen[g] > kept else "no"])

    with open(os.path.join(args.out, "index_report.txt"), "w") as rep:
        rep.write(f"metadata\t{args.metadata}\n\ncolumns used\n")
        for k, v in cols.items():
            rep.write(f"  {k}\t{v or '(none)'}\n")
        rep.write(f"\nrows read\t{total}\n")
        rep.write(f"max per group\t{args.max_per_group}\tseed\t{args.seed}\n")
        rep.write(f"pool ids\t{'yes: ' + args.pool_ids if args.pool_ids else 'not used'}\n")
        rep.write("\ndropped\n")
        for k, v in dropped.most_common():
            rep.write(f"  {k}\t{v}\n")
        rep.write("\ncandidates per group (kept / in group)\n")
        for g in sorted(keep):
            rep.write(f"  {g}\t{len(keep[g])}\t{seen[g]}\n")
        rep.write(f"  other\t0\t{seen['other']}\n")
        ours_found = {g[4:] for g in keep if g.startswith("our_")}
        missing = sorted(our - ours_found)
        rep.write(f"\nour lineages with candidates\t{len(ours_found)} of {len(our)}\n")
        if missing:
            rep.write("  not found: " + ", ".join(missing) + "\n")

    print(open(os.path.join(args.out, "index_report.txt")).read())


if __name__ == "__main__":
    main()
