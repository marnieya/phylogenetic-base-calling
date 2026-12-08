"""Ground truth, reference and assembly from the indexing MSA, and coordinate helpers.

Pileup and prior positions are 1-based positions on the reference (Wuhan-Hu-1).
"""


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


def reference_columns(wh1_gisaid_msa_ref):
    """MSA column of each reference position: element 9 is the column of reference position 10."""
    return [p for p,b in enumerate(wh1_gisaid_msa_ref) if b!= "-"]


def ground_truth_start(ground_truth_assembly, wh1_gisaid_msa_ref):
    """First 1-based MSA column where both the ground truth and the reference have a character."""
    return [(i+1) for i,(gt,ref) in enumerate(zip(ground_truth_assembly, wh1_gisaid_msa_ref)) if (gt != "-") & (ref != "-")][0]


def on_reference(seq, wh1_gisaid_msa_ref):
    """The characters of an aligned sequence at the reference's non-gap columns."""
    return [s for s,ref in zip(seq, wh1_gisaid_msa_ref) if ref!= "-"]
