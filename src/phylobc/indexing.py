"""Ground truth, reference and assembly from the indexing MSA, and coordinate helpers.

Pileup and prior positions are 1-based positions on the reference (Wuhan-Hu-1).
"""

import os

# File-name markers of a subsample indexing MSA (real: <SRR>_sub<d>_gt_ref_msa.fasta;
# simulated: <EPI>_err_<beta>.simulated_<d>x_cov_gt_ref_msa.fasta).
SUBSAMPLE_MSA_MARKERS = ("sub", "_gt_ref_msa")


def read_indexing_msa(path):
    """Return (ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly), MSA-aligned.

    The indexing MSA is a single-line FASTA with either three records
    (ground truth, Wuhan-Hu-1 reference, subsample assembly: a subsample) or
    two (ground truth, reference: full depth, where the assembly being
    evaluated is the ground truth itself).

    A two-record MSA whose file name marks it as a subsample MSA (see
    SUBSAMPLE_MSA_MARKERS) is rejected: the subsample assembly is probably
    missing, and reading it as full depth would score the ground truth as SA.
    """
    with open(path) as f:
        gt_ref_msa = f.readlines()
    n_records = sum(line.startswith('>') for line in gt_ref_msa)
    headers_ok = all(gt_ref_msa[k].startswith('>') for k in range(0, 2 * n_records, 2)) if len(gt_ref_msa) >= 2 * n_records else False
    if n_records not in (2, 3) or not headers_ok:
        raise ValueError(f"{path}: expected a single-line FASTA with 2 or 3 records, found {n_records} records")
    name = os.path.basename(path)
    if n_records == 2 and any(m in name for m in SUBSAMPLE_MSA_MARKERS):
        raise ValueError(
            f"{path}: the file name marks a subsample MSA but it has only 2 records "
            f"(ground truth, reference); the subsample assembly is probably missing")
    ground_truth_assembly = gt_ref_msa[1].strip('\n') # the genome assembled from original reads
    wh1_gisaid_msa_ref = gt_ref_msa[3].strip('\n') # the Wuhan-Hu-1 reference genome
    if n_records == 3:
        subsample_assembly = gt_ref_msa[5].strip('\n') # the genome assembled from subsampled reads
    else:
        subsample_assembly = gt_ref_msa[1].strip('\n')
    return ground_truth_assembly, wh1_gisaid_msa_ref, subsample_assembly


def reference_columns(wh1_gisaid_msa_ref):
    """MSA column of each reference position: element 9 is the column of reference position 10."""
    return [p for p,b in enumerate(wh1_gisaid_msa_ref) if b!= "-"]


def ground_truth_start(ground_truth_assembly, wh1_gisaid_msa_ref):
    """First 1-based MSA column where both the ground truth and the reference have a character."""
    return [(i+1) for i,(gt,ref) in enumerate(zip(ground_truth_assembly, wh1_gisaid_msa_ref)) if (gt != "-") & (ref != "-")][0]


def on_reference(seq, wh1_gisaid_msa_ref):
    """The characters of an aligned sequence at the reference's non-gap columns."""
    return [s for s,ref in zip(seq, wh1_gisaid_msa_ref) if ref!= "-"]
