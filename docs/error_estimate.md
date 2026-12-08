# error_estimate

Maximum-likelihood estimate of a sequencing-error parameter ε, used to correct the tronko prior probabilities with the reads of a sample.

## Build

```
gcc -O2 -o error_estimate src/error_estimate/error_estimate.c -lm
```

## Run

Optimization (default): find the ε that maximizes the likelihood by golden-section search, and optionally write the corrected priors.

```
error_estimate <prefix>.PP.txt <prefix>_piledup.txt [--output corrected.<prefix>.PP.txt]
```

`--output` writes the corrected probabilities in the same format as the input PP file. This is how the corrected priors used by `call_bases.py` are made, one run per pileup.

Grid evaluation: evaluate the log-likelihood on a grid of ε values and write them to `grid_output.txt`.

```
error_estimate <prefix>.PP.txt <prefix>_piledup.txt --grid <min> <max> <npoints>
```

## Model

The program reports the ε that maximizes

```
L(ε) = Π_i Σ_b P(b,ε) · Π_j l_ijb,    P(b,ε) = (P_b + ε/4) / (1 + ε)
```

over positions i, bases b and reads j, where P_b is the tronko prior for base b and l_ijb the likelihood of read j given base b.

## Inputs

- PP file: tab-separated with a header (`position, PP_A, PP_C, PP_G, PP_T`).
- Pileup file: samtools pileup format (reference, position, reference base, depth, read bases, base qualities).
