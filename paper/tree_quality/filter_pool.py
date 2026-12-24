#!/usr/bin/env python3
"""Build a working pool of SARS-CoV-2 genomes for the tree-quality benchmark.

Reads unaligned FASTA on stdin, keeps sequences that are long enough and not too ambiguous,
drops exact duplicate identifiers, and writes one-line-per-sequence FASTA.

Sequence data never belongs in the repository: the output goes under $OUT.
"""

import argparse
import sys


def records(fh):
    name, chunks = None, []
    for line in fh:
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(chunks)
            name, chunks = line[1:].strip(), []
        else:
            chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--min-length", type=int, default=29000)
    p.add_argument("--max-ambig", type=float, default=0.05, help="maximum fraction of N")
    p.add_argument("--out", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--limit", type=int, default=0, help=">0: stop after this many kept sequences")
    args = p.parse_args()

    seen = set()
    kept = short = ambiguous = duplicate = 0
    with open(args.out, "w") as out:
        for name, seq in records(sys.stdin):
            ident = name.split()[0] if name else ""
            if len(seq) < args.min_length:
                short += 1
                continue
            n_count = seq.count("N") + seq.count("n")
            if len(seq) and n_count / len(seq) > args.max_ambig:
                ambiguous += 1
                continue
            if ident in seen:
                duplicate += 1
                continue
            seen.add(ident)
            out.write(f">{ident}\n{seq}\n")
            kept += 1
            if args.limit and kept >= args.limit:
                break

    total = kept + short + ambiguous + duplicate
    with open(args.report, "w") as rep:
        rep.write(
            f"read\t{total}\nkept\t{kept}\ntoo_short\t{short}\n"
            f"too_ambiguous\t{ambiguous}\nduplicate_id\t{duplicate}\n"
            f"min_length\t{args.min_length}\nmax_ambig\t{args.max_ambig}\n"
        )


if __name__ == "__main__":
    main()
