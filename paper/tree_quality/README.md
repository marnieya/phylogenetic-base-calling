# Tree quality and cost (revision of the 2026 preprint)

Reviewer items: R1.5, R1.22, R2.2, R2.3, R2.4, R3.1, R3.2, R3.9, R3.10.

Two questions in one experiment:

1. **Does the quality and representativeness of the reference tree change the calls?** Instead of adding another
   virus, SARS-CoV-2 is subsampled: smaller reference sets (a stand-in for sparse sampling) and, for each clade
   group of our samples, three ways of representing that group in the reference.
2. **What does the method cost?** Every stage is timed and its peak memory recorded, at each reference size, so the
   response can state the one-off cost (alignment, tree, database) separately from the per-sample cost
   (placement, calling).

Everything is written under `$OUT`. **No sequence data, subset, alignment, tree or database belongs in this
repository** — only the scripts.

## Status

- **Benchmark stages: usable.** `preflight`, `bench-pool`, `bench-draw`, `bench-align`, `bench-tree`, `bench-table`.
- **Metadata index, subset selection and their alignments: usable.** `meta-header`, `pool-ids`,
  `subset-index`, `subset-select`, `subset-extract`, `subset-align`, `subset-slice`.
- **R3.2 distances: usable.** `r32-candidates`, `r32-align`, `r32-nearest`.
- **From tree building onwards: not written yet** (trees per subset, tronko-build, tronko-assign, calls,
  figures), and blocked: see "The tronko problem" below.

## R3.2: how far our samples are from what the reference could have held

```sh
./run.sh r32-candidates   # pool sequences collected before the cutoff, up to R32_PER_LINEAGE per lineage
./run.sh r32-align        # our ground-truth genomes and those candidates, in one alignment
./run.sh r32-nearest      # per sample: nearest candidate, distance, the sites that differ
./run.sh r32-sites [sub5] # accuracy and call rate at those sites, from the calls that already exist
```

No tronko is involved, so this runs today. The reviewers ask for the distance from each sample to the closest
haplotype in the reference database; the database's MSA is not in hand, so the stand-in is every pool sequence
**collected before the database's cutoff** — if nothing deposited by then matches a sample, the database did not
hold it either, whatever it happened to include. The write-up has to say that plainly.

Positions count only where both sequences have an unambiguous base, and `nearest.tsv` reports how many positions
were compared next to every distance. **Deposit date, not collection date.** The candidate set stands in for the reference database, so what
matters is whether a sequence had been *submitted* by the cutoff. `R32_DATE_FIELD` defaults to
`date_submitted` and the stage fails rather than fall back if the metadata lacks it, because collection date
is wrong in both directions: a genome collected before the cutoff but submitted after it was never in the
database, and GenBank collection dates are sometimes impossible. Filtering on collection date made every
sample look ~8 mutations from the reference era instead of ~30, because the nearest "pre-cutoff" sequences
were JN.1 genomes dated 2020-2022 and submitted in 2024. UShER's public metadata has no submission date; the
Nextstrain open build's `metadata.tsv.zst` does.

`distinguishing_sites.tsv` lists the positions that separate each sample
from its nearest neighbour, and `r32-sites` scores exactly those positions in the calls that already exist.

`r32-sites` reports, per sample, accuracy and call rate for SA and for PP **at the distinguishing sites** and
**over all sites**, so the answer to "are the mutations that make this sample unusual recovered?" is stated
next to the sample's own baseline rather than against a global average. Calls are compared with the paper's own
`compare_nucleotides` (IUPAC-aware; a position where either side is N or a gap counts as not called), and the
PP threshold is applied in log10 space, since `PP_val` in the `_precise` files is log10(probability). The
threshold defaults to the paper's recommended 1 - 1e-5 and the depth to `sub5`; both are config settings, and
the depth can also be given as an argument (`./run.sh r32-sites sub1`).

## The tronko problem

Public tronko (github.com/lpipes/tronko) builds databases and assigns reads, but `tronko-assign` outputs an
assignment table only — `Readname, Taxonomic_Path, Score, Forward_Mismatch, Reverse_Mismatch, Tree_Number,
Node_Number`. **It emits no per-site posterior probabilities**, which is what the base caller needs. Those come
from the lab's `big_tronko` build and its `print-PP`, which is not public. Whether `big_tronko` can place
against a database built by public `tronko-build` is unverified, and that question gates every stage from
tronko-build onwards. Everything before it (subsets, alignments, trees, and all of R3.2) is unaffected.

`tronko-build -l -t <rooted Newick> -m <MSA, one line per sequence> -x <taxonomy> -d <existing dir>` writes
`reference_tree.txt`; the taxonomy is `header<TAB>domain;phylum;class;order;family;genus;species`, the three
files must use identical names, and the tree must be rooted (the lab's earlier RAxML tree is not).

## The experiment (settled 2026-12-24)

The samples are the 65 Omicron runs. Two factors, plus the tree builder:

- **reference size N**: 100, 500, 1,000, 5,000.
- **Omicron representation**: all 34 of our lineages present / exactly one Omicron sequence (not one of ours) /
  no Omicron at all. **In every case the rest of the reference is non-Omicron**, in equal parts Alpha, Beta,
  Gamma and Delta, so the three levels differ only in how much of Omicron the reference holds.
- **tree builder**: FastTree and RAxML for each subset.

3 x 4 x 2 = 24 databases. One pool is aligned once and every subset is sliced from it, so all cells share the
reference's coordinates. Calls at 5x, with depth and PP threshold as parameters.

The reviewers' "what if the clade is absent" case is not built as a condition: the paper's real data already is
that case (64 of the 81 samples were collected after the reference was built), which the response states instead.

## Metadata index

```sh
./run.sh meta-header     # the metadata table's columns (they differ between releases)
./run.sh pool-ids        # the ids the pool holds, one per line (one pass over the pool)
./run.sh subset-index    # one pass over the metadata: candidates per group; no sequences are read
```

Run `pool-ids` first: the metadata release and the pool are different snapshots, so a record in the metadata is
not necessarily a sequence we have. With the id file present, `subset-index` keeps only records the pool holds
and reports the rest as `not_in_pool`; without it, it says so and indexes everything.

A group with more records than `INDEX_MAX_PER_GROUP` (default 50,000) is **sampled uniformly at random**, not
truncated: metadata files are ordered by name or accession, so keeping the first N would choose by country and
submitter. `group_counts.tsv` reports both what was kept and how big the group was.

Groups: `our_<lineage>` (one per lineage of our samples), `omicron_other`, `alpha`, `beta`, `gamma`, `delta`, and
`other` (counted, not kept). The counts decide what is feasible: a quarter of N=5,000 from Beta and a quarter
from Gamma is the tightest requirement, since both are rare in GenBank-derived pools.

## Subset selection

```sh
./run.sh subset-select   # one id list per scheme x N x seed, from the indexed groups
```

- **all**: one sequence per Omicron lineage of our samples (as many lineages as the index found).
- **one**: exactly one Omicron sequence, from `omicron_other`, so its lineage is not one of ours.
- **none**: no Omicron.

The rest of every subset is backbone, in equal parts Alpha, Beta, Gamma and Delta. A backbone group with too few
candidates gives what it has and the shortfall is spread over the others; if the backbone runs out altogether the
subset is smaller than N and `subsets_summary.tsv` says so in its `shortfall` column — no subset is quietly
padded with something else.

Draws are **nested**: within a group the candidates are shuffled once per seed and a subset of size q takes the
first q, so the N=100 subset sits inside the N=500 one and differences between sizes are not draw noise.
Selection is by lineage, since metadata cannot say whether a sequence is identical to one of our samples; how
many of our 64 haplotypes have an exact match is measured later, from the alignment.

The reference genome is not drawn from the pool: the alignment stage adds it to every subset, where it roots the
tree and fixes the coordinates.

## Sequences and alignments

```sh
./run.sh subset-extract   # the union of all subsets, pulled from the pool in one pass
./run.sh subset-align     # one mafft run against the reference; its timing lands in bench_align.tsv
./run.sh subset-slice     # one alignment per subset, reference first
```

Because the draws are nested, the union is about the size of the largest subset (roughly N plus the Omicron
sequences), so this is one alignment of a few thousand sequences, not one per subset. Every subset therefore
has identical columns, and nothing differs between cells except which sequences the tree is built from.
`subset-extract` fails loudly, naming the subsets involved, if the pool lacks an id; with `pool-ids` in place
that should not happen.

The alignment is reference-guided (`--keeplength --addfragments`), so it keeps the reference's 29,903 columns
and the priors, `error_estimate` and the calls work unchanged. Its wall-clock, CPU and peak memory are recorded
in `bench_align.tsv` under the stage name `align-union`, so the one-off cost of this step is measured too.

## Benchmark

```sh
cp config.example.sh config.sh    # edit OUT, REF_FASTA, POOL_FASTA
./run.sh preflight                # which aligners and tree builders are usable here
./run.sh bench-pool               # working pool: long enough, not too ambiguous, unique ids
./run.sh bench-draw               # deterministic draws (seqtk sample -s<seed>) at each N
./run.sh bench-align              # each aligner on each draw
./run.sh bench-tree               # each tree builder on the reference-guided alignments
./run.sh bench-table              # one cost table per stage, tool and N
```

Stages can be rerun: a draw that exists is kept, and a cell with a successful row in the TSV is skipped.
`BENCH_POOL_LIMIT=20000` builds a trial pool quickly instead of reading the whole source.

### Aligners

- `mafft-addfragments`: `mafft --6merpair --keeplength --addfragments <draw> <ref>` — reference-guided, so the
  output keeps the reference's coordinates (29,903 columns) and insertions relative to it are dropped. This is
  what the priors, `error_estimate` and the calls assume, so it is the path the experiment uses. Its output
  includes the reference sequence itself (N+1 records), which the tree stage needs for rooting.
- `nextclade`: `nextclade run --input-ref <ref>` — also reference-guided and much faster; same column count,
  reference not included in the output. With `-d sars-cov-2` it also assigns Pango lineage and Nextstrain clade,
  which the later clade-scheme stages need.
- `famsa-denovo`: de novo, **for the cost comparison only**. Its columns are not the reference's, so its output
  is not used for calling. It stands in for the de novo path the production database was built with, whose cost
  grows faster than the reference-guided one; without it the cost table would understate what rebuilding a
  reference actually takes.

### Tree builders

`fasttree` (`FastTree -nt -gtr`), `raxml-ng` (`--search --model GTR+G --tree pars{1}`), optionally `iqtree`
(`-fast`). raxml-ng is the expensive stage and is skipped above `BENCH_RAXML_MAX_N` (default 1,000) unless
`BENCH_FORCE_RAXML=1`; run the benchmark first and decide from its numbers where to cap it.

### First numbers (laptop, 4 threads, trial pool of 20,000 open GenBank sequences)

| tool | N=100 | N=500 | per 1,000 sequences |
|---|---|---|---|
| mafft --addfragments | 4.6 s | 16.7 s | ~33 s |
| nextclade | 0.8 s | 2.7 s | ~5 s |

Both are near-linear in N, so alignment is not the bottleneck at these sizes — tree inference is. These are
laptop numbers for sanity only; the numbers for the response come from the cluster run.

## Notes

- The benchmark pool can be the Nextstrain **open** (GenBank) bulk download, which is unrestricted and lets
  reviewers reproduce the cost numbers. The paper's own reference database is the GISAID MSA of 2023-08-14;
  where the two differ, the response has to say which was used for what.
- Peak memory needs GNU `time` (`/usr/bin/time -v`); without it the TSV still records wall-clock time.
- The production (Bridges-2) numbers for the full database are measured separately with `sacct` on the recorded
  job ids, not here.

## Building the databases

`./run.sh subset-prepare`, `subset-tree` and `db-build` turn each subset alignment into a tronko database,
with timings in `bench/bench_db.tsv` in the same columns as the other tables.

- **prepare** collapses identical sequences (RAxML-NG drops duplicates itself, which would leave the tree, MSA
  and taxonomy disagreeing about which names exist; collapsing first also keeps both builders on the same
  input), sanitises names for Newick, and writes `msa.fasta`, `taxonomy.txt`, `labels.tsv` and
  `duplicates.tsv`. A subset of N sequences becomes a database of fewer unique haplotypes: both numbers are in
  `prepare_report.txt` and belong in the cost table.
- **tree** builds with FastTree and RAxML-NG (`TREE_BUILDERS`) and roots each tree on the reference with
  `reroot_newick.py`, since tronko-build needs a rooted tree and both builders give unrooted ones. RAxML-NG is
  skipped above `TREE_RAXML_MAX_N` (1000) unless `TREE_FORCE_RAXML=1`, and runs one search rather than the
  default twenty (`RAXML_ARGS`).
- **build** runs `tronko-build -l -t <rooted tree> -m <msa> -x <taxonomy> -d <dir>` per subset and builder.

The taxonomy is synthetic: five fixed ranks, then Nextstrain clade and Pango lineage with the label. Only the
last two carry information, which is all tronko's LCA needs for a single-species tree.

**Placement is not here.** Public `tronko-assign` reports an assignment table and no per-site posteriors, so
the priors still need the lab's `big_tronko` and `print-PP`. Everything above is independent of that question:
the alignments and trees stay valid whichever build does the placing, and the tree-building costs they measure
are what R2.4 asks for.

Tables are written with Unix line endings rather than csv's CRLF default, because `awk`, `cut` and `sort` read
them too and a trailing carriage return silently breaks the last column.

## Re-running after something changes

Every stage skips work that is already done, and each compares its output against the inputs it was made
from: a stage whose inputs are newer rebuilds rather than skipping. That distinction matters. The first
re-run after the deposit-date fix reused the candidate set it was meant to replace, because the candidate
FASTA and the alignment already existed, and the report came back with the same distances as before - a
corrected pipeline reporting the uncorrected answer. Inputs are compared by modification time, so after
editing a script by hand, touch the file it writes from, or delete the output you want rebuilt.
