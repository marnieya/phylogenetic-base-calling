"""Command line: `phylobc call <sample>_piledup.txt <results_dir>/`.

`call` reads <results_dir>/<sample>_piledup.txt, the indexing MSA
(<prefix>_gt_ref_msa.fasta for a subsample, <prefix>_pwise_msa.fasta at full
depth) and the tronko priors in <results_dir>/tronko_PP/ (<prefix>.PP.txt and
corrected.<prefix>.PP.txt), and appends one row per called position to
<results_dir>/<sample>_prob_calls_pr_scaling<condition>_precise.txt for each
prior-scaling condition. The header row is not written; paths are joined by
string concatenation, so <results_dir> needs its trailing slash.
"""

import os
os.environ["OMP_NUM_THREADS"] = '4'
os.environ["OPENBLAS_NUM_THREADS"] = '4'
os.environ["MKL_NUM_THREADS"] = '4'

import argparse

from phylobc.calling import call_pileup, write_calls
from phylobc.indexing import read_alignment
from phylobc.naming import parse_sample_names, prior_id
from phylobc.priors import read_priors


def call(pileup_file, pileup_results_path):
    prefix, prefix_base = parse_sample_names(pileup_file)
    ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly = read_alignment(
        pileup_results_path, prefix, prefix_base)
    pid = prior_id(prefix)
    const_bases_prior_dict = read_priors(pileup_results_path + "/tronko_PP/" + pid + ".PP.txt")
    mle_bases_prior_dict = read_priors(pileup_results_path + "/tronko_PP/corrected." + pid + ".PP.txt")

    pileup_dict = call_pileup(pileup_results_path + pileup_file,
                              ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly,
                              const_bases_prior_dict, mle_bases_prior_dict)
    write_calls(pileup_results_path, prefix, prefix_base, pileup_dict,
                ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="phylobc", description="Phylogenetically informed base calling.")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("call", help="call bases from one pileup (paper call-file format)")
    p.add_argument("pileup_file", help="pileup file name, relative to results_dir (<sample>_piledup.txt)")
    p.add_argument("results_dir", help="directory with the pileup, indexing MSA and tronko_PP/ (with trailing slash)")
    args = parser.parse_args(argv)
    if args.command == "call":
        call(args.pileup_file, args.results_dir)


if __name__ == "__main__":
    main()
