"""Sample names derived from the paper's file-naming conventions.

To be replaced by sample-sheet IDs in the workflow.
"""

import re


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


def prior_id(prefix):
    """Prefix of the tronko PP files for this pileup."""
    return re.sub('_rep.*','',prefix)
