"""Command line.

    phylobc format-priors --raw RAW --out OUT

`format-priors` writes a formatted copy of a raw tronko print-PP file (four
probabilities per line) with a header row and a 1-based position column, the
format `call` and error_estimate read. It never edits the raw file.

    phylobc call --pileup P --msa M --priors PP --corrected-priors CPP
                 --label L --out-prefix O [--conditions MLE,0.001,0.0]

`call` reads one pileup, its indexing MSA (3 records for a subsample:
ground truth, reference, subsample assembly; 2 for full depth: ground truth,
reference) and the tronko priors, and writes one complete call file per
prior-scaling condition, <out-prefix>_pr_scaling<condition>_precise.txt, with
a header row and one row per called position. --label fills the `sample`
column. The MLE condition uses the corrected priors; the numeric conditions
scale the uncorrected priors.
"""

import os
os.environ["OMP_NUM_THREADS"] = '4'
os.environ["OPENBLAS_NUM_THREADS"] = '4'
os.environ["MKL_NUM_THREADS"] = '4'

import argparse

from phylobc.calling import PRIOR_SCALING, call_pileup, write_calls
from phylobc.indexing import read_indexing_msa
from phylobc.priors import format_priors, read_priors


def parse_conditions(text):
    """'MLE,0.001,0.0' -> ['MLE', 0.001, 0.0]."""
    conditions = []
    for item in text.split(','):
        item = item.strip()
        if item == "MLE":
            conditions.append("MLE")
        else:
            try:
                conditions.append(float(item))
            except ValueError:
                raise argparse.ArgumentTypeError(f"condition must be MLE or a number, got {item!r}")
    if not conditions or len(set(map(str, conditions))) != len(conditions):
        raise argparse.ArgumentTypeError(f"conditions must be non-empty and distinct, got {text!r}")
    return conditions


def call(pileup, msa, priors, corrected_priors, label, out_prefix, conditions=PRIOR_SCALING):
    ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly = read_indexing_msa(msa)
    const_bases_prior_dict = read_priors(priors) if any(c != "MLE" for c in conditions) else {}
    mle_bases_prior_dict = read_priors(corrected_priors) if "MLE" in conditions else {}

    pileup_dict = call_pileup(pileup,
                              ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly,
                              const_bases_prior_dict, mle_bases_prior_dict, prior_scaling=conditions)
    return write_calls(out_prefix, label, pileup_dict,
                       ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly, prior_scaling=conditions)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="phylobc", description="Phylogenetically informed base calling.")
    sub = parser.add_subparsers(dest="command", required=True)
    fp = sub.add_parser("format-priors", help="add the header and position column to a raw print-PP file")
    fp.add_argument("--raw", required=True, help="raw print-PP output (4 tab-separated probabilities per line)")
    fp.add_argument("--out", required=True, help="formatted PP file to write (<prefix>.PP.txt); must differ from --raw")
    p = sub.add_parser("call", help="call bases from one pileup (paper call-file format)",
                       description=__doc__.split("\n\n", 4)[4], formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pileup", required=True, help="samtools pileup of the reads against the reference")
    p.add_argument("--msa", required=True, help="indexing MSA (single-line FASTA, 2 or 3 records)")
    p.add_argument("--priors", help="uncorrected tronko PP file (<prefix>.PP.txt); required for numeric conditions")
    p.add_argument("--corrected-priors", help="error_estimate-corrected PP file; required for the MLE condition")
    p.add_argument("--label", required=True, help="value of the `sample` column, e.g. SRR26069290_sub20")
    p.add_argument("--out-prefix", required=True, help="output path prefix; files are <prefix>_pr_scaling<c>_precise.txt")
    p.add_argument("--conditions", type=parse_conditions, default=PRIOR_SCALING,
                   help="comma-separated prior-scaling conditions (default: MLE,0.001,0.0)")
    args = parser.parse_args(argv)
    if args.command == "format-priors":
        try:
            n = format_priors(args.raw, args.out)
        except ValueError as e:
            parser.exit(1, f"phylobc format-priors: error: {e}\n")
        print(f"{args.out}\t{n} positions")
    elif args.command == "call":
        if "MLE" in args.conditions and not args.corrected_priors:
            parser.error("--corrected-priors is required for the MLE condition")
        if any(c != "MLE" for c in args.conditions) and not args.priors:
            parser.error("--priors is required for numeric prior-scaling conditions")
        for path in call(args.pileup, args.msa, args.priors, args.corrected_priors,
                         args.label, args.out_prefix, args.conditions):
            print(path)


if __name__ == "__main__":
    main()
