#!/usr/bin/env python3
"""Index a GenBank/UShER metadata table into the groups the tree-quality subsets are drawn from.

Reads the metadata (plain, .gz or .zst) once, assigns every record to one group, and writes

  <out>/group_counts.tsv        one row per group: candidates found
  <out>/candidates_<group>.tsv  id, strain, accession, lineage, clade, date, country  (one file per group)
  <out>/index_report.txt        which columns were used, and why records were dropped

Groups:
  our_<lineage>   the Omicron lineages of our samples, one group each (from --our-lineages)
  omicron_other   Omicron that is not one of those lineages
  alpha, beta, gamma, delta   the pre-Omicron variants of concern
  other           everything else (not used by the subsets)

Column names differ between metadata releases, so they are detected from the header; --show-header
prints the header and exits, and a missing lineage column is a clear error rather than a wrong answer.

No sequence data is read here: this is metadata only.
"""

import argparse
import csv
import gzip
import io
import os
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
    "country": ["country", "Country", "location"],
    "length": ["length", "genome_length"],
    "qc": ["QC_overall_status", "qc.overallStatus", "quality"],
    "host": ["host", "Host"],
}


def opener(path):
    if path.endswith(".zst"):
        p = subprocess.Popen(["zstdcat", path], stdout=subprocess.PIPE)
        return io.TextIOWrapper(p.stdout, errors="replace")
    if path.endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, errors="replace")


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
    p.add_argument("--max-per-group", type=int, default=200000,
                   help="keep at most this many candidates per group (the first ones seen)")
    p.add_argument("--show-header", action="store_true", help="print the metadata header and exit")
    args = p.parse_args()

    with opener(args.metadata) as fh:
        header_line = fh.readline().rstrip("\n")
        header = header_line.split("\t")
        if args.show_header:
            for i, h in enumerate(header, 1):
                print(f"{i}\t{h}")
            return

        cols = {k: pick(header, v) for k, v in CANDIDATES.items()}
        if not cols["lineage"]:
            sys.exit(
                "no lineage column found. Columns are:\n  " + "\n  ".join(header) +
                "\nAdd the right name to CANDIDATES['lineage'] in this script."
            )
        if not cols["strain"] and not cols["accession"]:
            sys.exit("neither a strain nor an accession column found; columns:\n  " + "\n  ".join(header))

        our = {l.strip() for l in open(args.our_lineages) if l.strip() and not l.startswith("#")}
        os.makedirs(args.out, exist_ok=True)

        counts, dropped = Counter(), Counter()
        files, writers = {}, {}

        def writer_for(group):
            if group not in writers:
                fh_out = open(os.path.join(args.out, f"candidates_{group}.tsv"), "w", newline="")
                w = csv.writer(fh_out, delimiter="\t")
                w.writerow(["id", "strain", "accession", "lineage", "clade", "date", "country"])
                files[group], writers[group] = fh_out, w
            return writers[group]

        reader = csv.reader(fh, delimiter="\t")
        idx = {k: (header.index(v) if v else None) for k, v in cols.items()}
        total = 0
        for row in reader:
            if len(row) < len(header):
                dropped["short_row"] += 1
                continue
            total += 1
            get = lambda k: (row[idx[k]].strip() if idx[k] is not None else "")  # noqa: E731
            lineage, clade = get("lineage"), get("clade")
            if not lineage or lineage in ("?", "Unassigned", "unclassifiable", "None"):
                dropped["no_lineage"] += 1
                continue
            if idx["host"] is not None and get("host") and get("host").lower() not in ("human", "homo sapiens"):
                dropped["non_human"] += 1
                continue
            if idx["qc"] is not None and get("qc") and get("qc").lower() in ("bad", "fail", "failed"):
                dropped["qc_bad"] += 1
                continue
            if args.min_length and idx["length"] is not None and get("length").isdigit():
                if int(get("length")) < args.min_length:
                    dropped["too_short"] += 1
                    continue
            group = classify(lineage, clade, our)
            if group == "other":
                counts["other"] += 1
                continue
            if counts[group] >= args.max_per_group:
                dropped["over_cap"] += 1
                continue
            strain, acc = get("strain"), get("accession")
            writer_for(group).writerow([strain or acc, strain, acc, lineage, clade, get("date"), get("country")])
            counts[group] += 1

        for fh_out in files.values():
            fh_out.close()

    with open(os.path.join(args.out, "group_counts.tsv"), "w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["group", "candidates"])
        for g in sorted(counts):
            w.writerow([g, counts[g]])

    with open(os.path.join(args.out, "index_report.txt"), "w") as rep:
        rep.write("columns used\n")
        for k, v in cols.items():
            rep.write(f"  {k}\t{v or '(none)'}\n")
        rep.write(f"\nrows read\t{total}\n")
        rep.write("dropped\n")
        for k, v in dropped.most_common():
            rep.write(f"  {k}\t{v}\n")
        rep.write("\ncandidates per group\n")
        for g in sorted(counts):
            rep.write(f"  {g}\t{counts[g]}\n")
        ours_found = [g for g in counts if g.startswith("our_")]
        missing = sorted(our - {g[4:] for g in ours_found})
        rep.write(f"\nour lineages with candidates\t{len(ours_found)} of {len(our)}\n")
        if missing:
            rep.write("  not found: " + ", ".join(missing) + "\n")

    print(open(os.path.join(args.out, "index_report.txt")).read())


if __name__ == "__main__":
    main()
