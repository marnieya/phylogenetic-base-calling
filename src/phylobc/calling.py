"""Posterior base calls per pileup position, and the paper's call-file rows.

For each pileup position, the per-read likelihoods are combined with the
tronko prior under three prior-scaling conditions (MLE-corrected, 0.001,
0.0). Output columns: sample, pos, n_reads, GT, SA, PR, LL, PP, PR_val,
LL_val, PP_val (*_val are log10 values).
"""

import os
import tempfile

import numpy as np

from phylobc.indexing import ground_truth_start, on_reference, reference_columns
from phylobc.pileup import BASES, read_likelihoods, strip_read_markers

PRIOR_SCALING = ["MLE", 0.001, 0.0]
CALL_HEADER = "sample,pos,n_reads,GT,SA,PR,LL,PP,PR_val,LL_val,PP_val"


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


def call_pileup(pileup_path, ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly,
                const_bases_prior_dict, mle_bases_prior_dict, prior_scaling=PRIOR_SCALING):
    """Return {condition: {pos: (pr_list, ll_list, pp_list, match_str, ref_base)}}."""
    # msa_dict_idx[9] will give us the index in the MSA corresponding to the 10th position of Wuhan-Hu-1
    msa_dict_idx = reference_columns(wh1_gisaid_msa_ref)
    # where does the ground truth assembly start? where does tronko prior end?
    ground_truth_pos_start = ground_truth_start(ground_truth_assembly, wh1_gisaid_msa_ref)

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


def output_path(out_prefix, c_name):
    """Call file for one prior-scaling condition: <out_prefix>_pr_scaling<condition>_precise.txt."""
    return out_prefix + '_pr_scaling' + str(c_name) + '_precise.txt'


def call_rows(label, pileup_dict, c_name, ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly):
    """Yield one call-file row (without newline) per called position for one condition."""
    sa_nogaps = on_reference(subsample_assembly, wh1_gisaid_msa_ref)
    gt_nogaps = on_reference(ground_truth_assembly, wh1_gisaid_msa_ref)
    ref_nogaps = [ref for ref in wh1_gisaid_msa_ref if ref!="-"]
    calls = pileup_dict.get(c_name, {})

    for pos,(s, g, ref) in enumerate(zip(sa_nogaps, gt_nogaps, ref_nogaps)):
        if g == "N": # if no call at full depth, skip
            continue
        pileup_pos = pos + 1
        if pileup_pos not in calls:
            # position not in the pileup; therefore we skip
            continue
        # position in the pileup; pileup dict contains scaled PR, LL, and PP
        pileup_entry = calls[pileup_pos]
        pileup_reads = len(pileup_entry[3])
        (r,l,p) = (BASES[np.nanargmax(e)] if np.nanargmax(e) < 4 else "N" for e in [pileup_entry[0], pileup_entry[1], pileup_entry[2] ])
        pr = np.log10(np.nanmax(pileup_entry[0])) if np.nanargmax(pileup_entry[0]) < 4 else np.nan
        ll = np.nanmax(pileup_entry[1]) if np.nanargmax(pileup_entry[1]) < 4 else np.nan # already log-scale, no further log10
        pp = np.log10(np.nanmax(pileup_entry[2])) if np.nanargmax(pileup_entry[2]) < 4 else np.nan
        if (l == "N" and p == "N"):
            # position in the pileup but has * (no reads)
            continue
        # compare methods only if a position was both: (1) in the pileup and (2) had reads
        yield ','.join([label, str(pileup_pos), str(pileup_reads), g, s, r, l, p, str(pr), str(ll), str(pp)])


def write_calls(out_prefix, label, pileup_dict,
                ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly, prior_scaling=PRIOR_SCALING):
    """Write one complete call file (header + rows) per condition; return their paths.

    Each file is written to a temporary file in the same directory and then
    renamed, so an interrupted run never leaves a partial call file, and a
    rerun replaces the previous output instead of appending to it.
    """
    out_dir = os.path.dirname(out_prefix) or "."
    os.makedirs(out_dir, exist_ok=True)
    written = []
    for c_name in prior_scaling:
        final = output_path(out_prefix, c_name)
        fd, tmp = tempfile.mkstemp(dir=out_dir, prefix=os.path.basename(final) + ".", suffix=".tmp")
        try:
            with os.fdopen(fd, 'w') as f:
                f.write(CALL_HEADER + '\n')
                for row in call_rows(label, pileup_dict, c_name,
                                     ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly):
                    f.write(row + '\n')
            umask = os.umask(0)
            os.umask(umask)
            os.chmod(tmp, 0o666 & ~umask)  # mkstemp creates 0600; use the usual permissions
            os.replace(tmp, final)
        except BaseException:
            if os.path.exists(tmp):
                os.remove(tmp)
            raise
        written.append(final)
    return written
