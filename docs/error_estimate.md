# error_estimate

Maximum-likelihood estimate of a sequencing-error parameter ε, used to correct the tronko prior probabilities with the reads of a sample. The corrected priors are the ones `phylobc call` uses for the `MLE` condition.

## Build

```
make -C src/error_estimate        # writes src/error_estimate/error_estimate
```

Needs a C compiler (the system `cc` by default; override with `make CC=gcc`) and the math library. Equivalent to `cc -O2 -o error_estimate error_estimate.c -lm`.

## Run

One run per pileup, on the formatted PP file (`phylobc format-priors`) for the same sample:

```
error_estimate <prefix>.PP.txt <prefix>_piledup.txt --output corrected.<prefix>.PP.txt
```

- Finds ε by golden-section search on [0, 10] (tolerance 1e-6) and writes the corrected probabilities to the `--output` file: same columns as the input PP file, tab-separated header `position, PP_A, PP_C, PP_G, PP_T`, one row per position of the input, six decimals.
- Progress and the result go to standard output; the line `Optimal epsilon (e): <value>` is the estimate. Keep standard output as a log: it is the only record of ε.
- `--output` must be the third argument. Without it, only ε is reported.

Grid evaluation of the log-likelihood (for checking the likelihood surface):

```
error_estimate <prefix>.PP.txt <prefix>_piledup.txt --grid <min> <max> <npoints>
```

writes `grid_output.txt` (`epsilon,log_likelihood`) in the current directory, so concurrent grid runs need separate directories. `--output` is ignored in this mode.

## Model

The program reports the ε that maximizes

```
L(ε) = Π_i Σ_b P(b,ε) · Π_j l_ijb,    P(b,ε) = (P_b + ε/4) / (1 + ε)
```

over positions i, bases b and reads j, where P_b is the tronko prior for base b and l_ijb the likelihood of read j given base b, from its base quality (match 1 − e, mismatch e/3, where e is the Phred error probability). The corrected priors are P(b, ε̂).

## Inputs

- PP file: tab- or space-separated, one header line (skipped), then `position PP_A PP_C PP_G PP_T`.
- Pileup file: samtools pileup format (reference, position, reference base, depth, read bases, base qualities). Read-start/end markers and indel annotations are removed, consuming exactly the declared indel length. A `.`/`,` read counts as the reference base; `*`, `N` and other characters are equally likely under every base, so they carry no information.

## Limits and failure modes

These are fixed in the code (`#define` at the top of `error_estimate.c`):

- A pileup line longer than 100,000 characters (`MAX_LINE_LENGTH`; roughly 50,000 reads at one position) is not read whole. The cut-off part becomes a mismatch between read and quality lengths (`Warning: Length mismatch ...` on standard error). Check for this warning on very deep data.
- At most 50,000 pileup positions (`MAX_SITES`) and 50,000 prior positions (`HASH_SIZE`). The corrected file is written in hash-table order, which is position order for a genome shorter than 50,000 bases.
- A pileup position with no row in the PP file stops the run with an error (exit status 1).
- If the `--output` file cannot be created, the program reports an error but still exits with status 0: check that the file exists.
