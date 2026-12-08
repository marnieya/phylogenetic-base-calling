#!/home/marniella/miniconda3/bin/python
"""Call bases from a samtools pileup using tronko phylogenetic priors.

Usage:
    call_bases.py <sample>_piledup.txt <results_dir>/

For each pileup position, computes per-base likelihoods from the reads and
their base qualities, combines them with the tronko prior for that position
under three prior-scaling conditions (MLE-corrected, 0.001, 0.0), and appends
one row per position to <sample>_prob_calls_pr_scaling<condition>_precise.txt
in <results_dir>. The header row is written by the calling shell script
(step3_call_bases_from_pileup.sh), which runs this once per subsample and
collects all subsamples of a sample in the same output files.

Output columns: sample, pos, n_reads, GT, SA, PR, LL, PP, PR_val, LL_val, PP_val
(*_val are log10 values).
"""

import os
os.environ["OMP_NUM_THREADS"] = '4'
os.environ["OPENBLAS_NUM_THREADS"] = '4'
os.environ["MKL_NUM_THREADS"] = '4'

import numpy as np
import re
import sys

PRIOR_SCALING = ["MLE", 0.001, 0.0]

header = ['A','C','G','T','-']


# ---------------------------------------------------------------------------
# Input parsing

def parse_sample_names(pileup_file):
    """Return (prefix, prefix_base) from the pileup file name.

    prefix is the subsample (or full) id, e.g. SRR26069290_sub20;
    prefix_base is the sample id, e.g. SRR26069290. They are equal for a
    full-depth SRA pileup.
    """
    if "SRR" in pileup_file:
        # for SRA
        prefix = re.sub('_piledup.txt','', pileup_file)
        prefix_base = re.sub('_sub.+', '', prefix)
    else:
        # for GISAID
        prefix = re.sub('_piledup.txt','', pileup_file)
        prefix_base =  re.sub('.sim.+', '', prefix) # re.sub('_[0-9]*\.*[0-9]+x_cov.sim.+', '', prefix)
    return prefix, prefix_base


def read_alignment(pileup_results_path, prefix, prefix_base):
    """Return (ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly), MSA-aligned."""
    if prefix != prefix_base:
        with open(pileup_results_path + prefix + '_gt_ref_msa.fasta') as f:
            gt_ref_msa = f.readlines()
        ground_truth_assembly = gt_ref_msa[1].strip('\n') # the genome assembled from original reads
        wh1_gisaid_msa_ref = gt_ref_msa[3].strip('\n') # the Wuhan-Hu-1 reference genome
        subsample_assembly = gt_ref_msa[5].strip('\n') # the genome assembled from subsampled reads
    else:
        with open(pileup_results_path + prefix + '_pwise_msa.fasta') as f:
            gt_ref_msa = f.readlines()
        ground_truth_assembly = gt_ref_msa[1].strip('\n')
        subsample_assembly = gt_ref_msa[1].strip('\n')
        wh1_gisaid_msa_ref = gt_ref_msa[3].strip('\n')
    return ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly


def read_priors(path):
    """Read a tronko PP file into {pos: array([A, C, G, T, 0])}."""
    priors = {}
    with open(path) as f:
        next(f)
        for line in f:
            (pos,prior_A,prior_C,prior_G,prior_T) = (float(i) for i in str.split(line.strip("\n"), '\t'))
            priors[int(pos)] = np.array([prior_A,prior_C,prior_G,prior_T,0],dtype='float64')
    return priors


def strip_read_markers(match_str):
    """Reduce a pileup read-bases string to one character per read.

    Removes read-start markers (^ plus the mapping-quality character, which
    can be any character), read-end markers ($), and insertion/deletion
    annotations. An annotation is +N or -N followed by exactly N bases, so
    the parser reads the length rather than matching letters: in '.-1Gg' the
    deleted base is 'G' and 'g' is the next read.
    """
    reads = []
    i = 0
    n = len(match_str)
    while i < n:
        c = match_str[i]
        if c == '^':  # read start; the next character is its mapping quality
            i += 2
        elif c == '$':  # read end
            i += 1
        elif c == '+' or c == '-':  # indel annotation: +N/-N then N bases
            j = i + 1
            while j < n and match_str[j].isdigit():
                j += 1
            if j == i + 1:
                raise ValueError(f"indel marker without a length in pileup bases: {match_str!r}")
            i = j + int(match_str[i + 1:j])
        else:
            reads.append(c)
            i += 1
    return ''.join(reads)


# ---------------------------------------------------------------------------
# Per-read likelihoods

def get_other_match(m,e):
    # probs             A       C       G       T       -
    match m:
        case 'R': #     X               X
            return [(1-e)/2, e/2    , (1-e)/2, e/2    ,  0]
        case 'Y': #             X               X
            return [e/2    , (1-e)/2, e/2    , (1-e)/2,  0]
        case 'S': #             X       X
            return [e/2    , (1-e)/2, (1-e)/2, e/2    ,  0]
        case 'W': #     X                       X
            return [(1-e)/2, e/2    , e/2    , (1-e)/2,  0]
        case 'K': #                     X       X
            return [e/2    , e/2    , (1-e)/2, (1-e)/2,  0]
        case 'M': #     X       X
            return [(1-e)/2, (1-e)/2, e/2    , e/2    ,  0]
        case 'B': #             X       X       X
            return [e      , (1-e)/3, (1-e)/3, (1-e)/3,  0]
        case 'D': #     X               X       X
            return [(1-e)/3, e      , (1-e)/3, (1-e)/3,  0]
        case 'H': #     X       X               X
            return [(1-e)/3, (1-e)/3, e      , (1-e)/3,  0]
        case 'V': #     X       X       X
            return [(1-e)/3, (1-e)/3, (1-e)/3, e      ,  0]

def get_q(ref, m, e):
    qualities = [e/3]*4 + [0]
    if m==',' or m=='.':
        m = ref
    if m.upper() in header:
        qualities[header.index(m.upper())] = 1-e
        return qualities
    elif m=='*' or m=='N' or m=='n': # deletion placeholder or unknown base (either strand): uninformative
        return [1]*5
    elif m.upper() in ['R','Y','S','W','K','M','B','D','H','V']:
        return get_other_match(m.upper(),e)
    return [np.nan]*5


def read_likelihoods(ref_base, match_str, phred_list):
    """Per-read likelihood rows (A, C, G, T, -) for one position's reads."""
    return np.array([get_q(ref_base, m, pow(10, -(ord(p) - 33) / 10.0)) for m, p in zip(match_str, phred_list)], dtype='float')


# ---------------------------------------------------------------------------
# Posterior for one position under one prior-scaling condition

def position_probabilities(q_list, ll_list_raw, prior, c, sub_base):
    """Return (pr_list, ll_list, pp_list) for one position.

    q_list: per-read likelihood rows; ll_list_raw: their product over reads.
    prior: the tronko prior array (A, C, G, T, 0); c: the pr_scaling constant.
    sub_base: the subsample-assembly character used for the no-call-at-gap rule.
    pr_list and pp_list are normalized over A, C, G, T; ll_list is log10.
    """
    ll_list = ll_list_raw.copy() # fresh linear copy each iteration; ll_list gets overwritten below
    pr_list = prior
    # prior "scaling" : Pi* = (Pi+c/4)/(c+ P1+P2+P3+P4)
    pr_list = [(p + c/4)/(np.sum(pr_list) + c) for p in pr_list[:4]] + [pr_list[4]]
    pp_list = pr_list
    pp_list = np.multiply(pr_list, ll_list, dtype=float) # try normal calculations
    if (np.sum(ll_list) == 0) or (np.sum(pp_list) == 0): # we have underflow
        log_pr_list = np.append(np.log10(pr_list[:4]),0) # get log priors
        log_ll_list = np.nansum( # get log likelihoods
            [ np.log10(np.append(q[:4], np.min(q[:4]) / 10.0)) if (np.sum(q) < 5) else np.array([0]*5) for q in q_list ], axis = 0)
        if (np.sum(log_ll_list) == 0.0) and (sub_base == '-'):
            log_pp_list = np.array([-1]*4 + [0]) # we do not make a call if there is a gap
        else:
            log_pp_list = np.add(log_pr_list, log_ll_list) # get log posteriors if no gap
        ll_list = log_ll_list # keep raw log likelihoods as-is, no shift/exponentiate (that round trip is what collapsed them to 0)
        pp_list = [np.power(10, pp - np.max(log_pp_list), dtype=float) for pp in log_pp_list] # normalize log posteriors, exponent
    else: # normal calculations can proceed
        if (np.sum(ll_list) == 5.0) and (sub_base == '-'):
            pp_list = np.array([0]*4 + [1]) # we do not make a call if there is a gap
            ll_list = np.array([-np.inf]*4 + [0])
        else:
            pp_list = np.multiply(pr_list, ll_list) # get posteriors if no gap
            with np.errstate(divide='ignore'):
                ll_list = np.append(np.log10(ll_list[:4]), -np.inf) # convert to log space to match underflow branch; index 4 is a placeholder that must never win the argmax
    # probabilities need to sum to 1
    pp_list = np.append(np.divide(pp_list[:4],sum(pp_list[:4]), dtype=float), pp_list[4])
    pr_list = np.append(np.divide(pr_list[:4],sum(pr_list[:4]), dtype=float), pr_list[4])
    return pr_list, ll_list, pp_list


# ---------------------------------------------------------------------------
# Whole-pileup calling and output

def call_pileup(pileup_path, ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly,
                const_bases_prior_dict, mle_bases_prior_dict, prior_scaling=PRIOR_SCALING):
    """Return {condition: {pos: (pr_list, ll_list, pp_list, match_str, ref_base)}}."""
    # msa_dict_idx[9] will give us the index in the MSA corresponding to the 10th position of Wuhan-Hu-1
    msa_dict_idx = [p for p,b in enumerate(wh1_gisaid_msa_ref) if b!= "-"]
    # where does the ground truth assembly start? where does tronko prior end?
    ground_truth_pos_start = [(i+1) for i,(gt,ref) in enumerate(zip(ground_truth_assembly, wh1_gisaid_msa_ref)) if (gt != "-") & (ref != "-")][0]

    pileup_dict = {}
    # pileups are in terms of pos
    with open(pileup_path) as f:
        for line in f:
            # read and store pileup info; we will need it later
            (pos, ref_base, n_reads, match_str, phred_list) = str.split(line.strip('\n'), '\t')[1:6]
            pos = int(pos)
            if (pos < ground_truth_pos_start) or (pos >= len(msa_dict_idx)):
                continue
            msa_idx = msa_dict_idx[pos-1]
            is_insertion = (wh1_gisaid_msa_ref[msa_idx] == '-')
            is_deletion = (ground_truth_assembly[msa_idx] == '-')
            if is_deletion or is_insertion:
                continue
            # read likelihoods & calculate posteriors
            match_str = strip_read_markers(match_str)
            q_list = read_likelihoods(ref_base, match_str, phred_list)
            ll_list_raw = np.prod(q_list, axis=0, dtype=float)
            for c_name in prior_scaling:
                # translate pos to be wrt Wuhan-Hu ref so we can get tronko prior
                if c_name != "MLE":
                    prior = const_bases_prior_dict[pos] #unaltered priors, to be scaled
                    c=c_name
                else:
                    prior = mle_bases_prior_dict[pos] #priors already corrected, treat scaling as c=0
                    c=0.0
                pr_list, ll_list, pp_list = position_probabilities(
                    q_list, ll_list_raw, prior, c, subsample_assembly[pos-1])
                if c_name in pileup_dict:
                    pileup_dict[c_name][pos] = (pr_list, ll_list, pp_list, match_str, ref_base)
                else:
                    pileup_dict[c_name] = {pos:(pr_list, ll_list, pp_list, match_str, ref_base)}
    return pileup_dict


def write_calls(pileup_results_path, prefix, prefix_base, pileup_dict,
                ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly, prior_scaling=PRIOR_SCALING):
    """Append one row per called position to each condition's output file."""
    sa_nogaps = [sa for sa,ref in zip(subsample_assembly, wh1_gisaid_msa_ref) if ref!= "-"]
    gt_nogaps = [gt for gt,ref in zip(ground_truth_assembly, wh1_gisaid_msa_ref) if ref!="-"]
    ref_nogaps = [ref for ref in wh1_gisaid_msa_ref if ref!="-"]

    for c_name in prior_scaling:
        with open(pileup_results_path + prefix_base + '_prob_calls_pr_scaling' + str(c_name) + '_precise.txt', 'a') as f:
            for pos,(s, g, ref) in enumerate(zip(sa_nogaps, gt_nogaps, ref_nogaps)):
                if g == "N": # if no call at full depth, skip
                    continue
                pileup_pos = pos + 1
                if pileup_pos not in pileup_dict[c_name]:
                    # position not in the pileup; therefore we skip
                    continue
                # position in the pileup; pileup dict contains scaled PR, LL, and PP
                pileup_entry = pileup_dict[c_name][pileup_pos]
                pileup_reads = len(pileup_entry[3])
                (r,l,p) = (header[np.nanargmax(e)] if np.nanargmax(e) < 4 else "N" for e in [pileup_entry[0], pileup_entry[1], pileup_entry[2] ])
                pr = np.log10(np.nanmax(pileup_entry[0])) if np.nanargmax(pileup_entry[0]) < 4 else np.nan
                ll = np.nanmax(pileup_entry[1]) if np.nanargmax(pileup_entry[1]) < 4 else np.nan # already log-scale, no further log10
                pp = np.log10(np.nanmax(pileup_entry[2])) if np.nanargmax(pileup_entry[2]) < 4 else np.nan
                if (l == "N" and p == "N"):
                    # position in the pileup but has * (no reads)
                    continue
                # compare methods only if a position was both: (1) in the pileup and (2) had reads
                if prefix == prefix_base:
                    # only for the full datasets
                    f.write(','.join([prefix + "_full", str(pileup_pos), str(pileup_reads), g, s, r, l, p, str(pr), str(ll), str(pp)]) + '\n')
                else:
                    # for the subsamples
                    f.write(','.join([prefix, str(pileup_pos), str(pileup_reads), g, s, r, l, p, str(pr), str(ll), str(pp)]) + '\n')


def main(argv):
    pileup_file = argv[1]
    pileup_results_path = argv[2]

    prefix, prefix_base = parse_sample_names(pileup_file)
    ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly = read_alignment(
        pileup_results_path, prefix, prefix_base)
    prior_id = re.sub('_rep.*','',prefix)
    const_bases_prior_dict = read_priors(pileup_results_path + "/tronko_PP/" + prior_id + ".PP.txt")
    mle_bases_prior_dict = read_priors(pileup_results_path + "/tronko_PP/corrected." + prior_id + ".PP.txt")

    pileup_dict = call_pileup(pileup_results_path + pileup_file,
                              ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly,
                              const_bases_prior_dict, mle_bases_prior_dict)
    write_calls(pileup_results_path, prefix, prefix_base, pileup_dict,
                ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly)


if __name__ == "__main__":
    main(sys.argv)
