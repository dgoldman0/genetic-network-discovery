# Adaptive Kinship

Adaptive Kinship screens pairs in a prepared public genotype panel. It learns
the expected mismatch rate from the people in that panel. The regional fit
allows the rate to vary across 10-centimorgan windows. Repeated marker
selections test whether both the full marker set and transversions support
the same interval. A separate comparison measures how often similar pairs
in the panel give a signal as strong as the one under review.

The [research workflow](https://github.com/dgoldman0/genetic-network-discovery/blob/main/RESEARCH_WORKFLOW.md) follows two screened pairs
into a Discovery search and a joint family fit. It shows how a study can
retain a lead when the available reference pairs limit its interpretation.

## Install and run

From the toolkit checkout, install just this package in a Linux environment
with Python 3.10 or later. Pip installs NumPy and SciPy. The package compiles
its native sources in temporary storage using `gcc` and `g++` with C++17.
The worker pool uses the Linux fork start method. The study repositories
and the other two toolkit packages are optional.

```sh
python3 -m pip install ./adaptive_kinship
adaptive-kinship --version
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 adaptive_kinship/tests/synthetic_panel.py demo
cd demo

adaptive-kinship screen --roster panel.tsv --archive panel.npz --snp markers.snp \
    --out results/screen --moments cache/moments.npz --all-pairs
adaptive-kinship stability --roster panel.tsv --archive panel.npz --snp markers.snp \
    --out results/stability --moments cache/moments.npz --workers 4
adaptive-kinship background --roster panel.tsv --archive panel.npz --snp markers.snp \
    --out results/background --cache cache/background --workers 4
```

The example creates a synthetic panel of 32 people. It includes a pair
with a repeatable segment, a genome-wide lead and an identity hold. For
your own study, run the same commands from a directory containing the
three inputs below. Use a fresh output directory.
To compare a run with saved tables, repeat the same command with `--replay`.
The comparison leaves the output directory intact. It can populate the
separate cache. Use a new moments file when any input changes. Background
checkpoints include a fingerprint of the panel, fit and implementation.
Keep one writer per cache. A background run can measure tens of thousands
of comparisons even on a panel with few flagged pairs. Pair matrices grow
quadratically with the number of people.

## Prepare the panel

* Supply a tab-separated roster with `genetic_id` and `master_id`. Each assay
  needs a unique genetic ID. Review identity and repeated assays before
  fitting. Keep at least 12 distinct primary people with unique master IDs.
  The optional `role` defaults to `PRIMARY`. Use `SELF_CTRL` to exclude a
  repeat assay. Record damage-restricted assays with `damage=1`. The screen
  also recognizes the original `_d` and `_pmd` naming conventions.
* The NumPy archive contains a Unicode vector `genetic_id` in roster order
  and a two-dimensional `uint8` array `packed_mat` with one row per assay.
  Each byte stores four genotypes in marker order, high bits first. Values
  0, 1 and 2 count copies of one allele. Use 3 for a missing genotype and
  pad the final byte. Include a scalar string `snp_sha256` to bind the
  archive to the marker file. Without it, the loader can check the width
  but cannot verify marker identity. Pickle loading is disabled.
* Use an ordered GRCh37 marker file. Each line contains the marker ID,
  numeric chromosome, genetic position in Morgans, base position and the
  two alleles, separated by whitespace. Include all sites in packing order.
  The loader applies the chromosome 6 and 8 exclusions and requires retained
  sites on all 22 autosomes.

The optional background argument `--exclude pairs.tsv` holds pairs with
columns `id1` and `id2` out of the reference pool. To describe read balance,
`--counts reads.npz` accepts a matching `snp_sha256`, Unicode `genetic_id`,
ordered vectors `chrom`, `bp`, `cm` and boolean `tv`, and integer allele
counts `a` and `b` with an assay per row and a site per column. Read
summaries cover pairs with both profiles available.

## Review the evidence

Start with `summary.tsv`. The genome-wide screen reports flagged pairs
in `screen.tsv`, chromosome profiles in `chromosomes.tsv` and candidate
intervals in `tracts.tsv`. Use `--all-pairs` to inspect unflagged pairs
and quality exclusions as well. Resolve `check_identity` cases before
drawing conclusions about kinship.

In the regional stability run, `pairs.tsv` distinguishes a genome-wide
lead from a reproducible segment. The `stable` label requires an interval
of at least 12 centimorgans at the same location in at least 11 of 20
priority draws. The 20 density controls are reported separately. Inspect
`draws.tsv` and `tracks.tsv` to see how those intervals move. Retain
quality-reviewed genome-wide leads for further study when segment support
is absent or unstable. Background ranks in `pairs.tsv` describe the
available matched comparisons. A rank of `NA` denotes insufficient peers.

Study-specific controls, chronology, identity decisions and calibration
remain the responsibility of the study. These screens do not establish a
pedigree or write network edges. Discovery requires independent evidence
under its own measurement protocol. For a joint fit of three to six people,
use the separate Genetic Kinship package.

## Compare full siblings with a parent and child

Use the experimental `first-degree` command when independent evidence
already supports a first-degree relationship. The two histories predict
the same average mismatch rate. They differ in where the mismatches fall.
A parent and child share one copy throughout each autosome. Full siblings
can share zero, one or two copies by descent (IBD0, IBD1 or IBD2).

From the repository root, create two synthetic controls and review them
in a single run. Repeat `--pair` with two primary genetic IDs for each
candidate in a real panel. Keep the full panel for background estimation.

```sh
python3 adaptive_kinship/tests/synthetic_panel.py --family family
OPENBLAS_NUM_THREADS=1 adaptive-kinship first-degree \
    --roster family/panel.tsv --archive family/panel.npz --snp family/markers.snp \
    --pair S08 S10 --pair S10 S11 --out review
```

Start with `review/summary.tsv`. For rows marked `conditional`, `delta` is
the natural log likelihood for siblings minus that for a parent and child.
S08 and S10 give a negative value. The siblings S10 and S11 give a positive
one. The label `strong` means a likelihood ratio of at least 10 to 1 between
these two histories. A mixture or a different relationship can also give
a large ratio. Check identity, sample quality and chronology separately.

* Compare all markers (`all`) with the transversion subset (`tv`). They
  overlap, so keep their scores separate. The original quality and identity
  holds still apply. The comparison excludes heterozygous calls and needs
  at least 3,000 shared single-allele sites including 600 transversions
  before spacing the markers. A stable segment is optional.
* Check whether the sign changes when dropping one chromosome at a time
  (`loco_min` to `loco_max`), choosing markers 20 more times (`draw_min` to
  `draw_max`), or changing the background by ±5% or the allele error rate
  to 1% or 2% (`perturbed_min` to `perturbed_max`). See `chromosomes.tsv` and
  `sensitivity.tsv` for individual results. Each range spans the smallest
  and largest scores observed in that check.
* In `profile.tsv`, **all three probabilities assume full siblings**, even
  when the parent–child model fits better. Each row gives the midpoint of
  a complete 1-centimorgan (cM) bin, its marker count and the probabilities
  of zero, one and two shared copies (`p0`, `p1`, `p2`). The last two
  columns give the range of `p2` over the 20 selections. An empty bin
  borrows information from elsewhere on the chromosome. With no markers on that chromosome,
  `prior_only` gives 0.25, 0.50 and 0.25. Use these profiles to prioritize
  follow-up. Summing `p2` would include sharing expected from the prior.

### Check runs of homozygosity

Long runs of homozygosity (ROH) can make a parent and child resemble
siblings. Supply independently estimated runs with `--roh runs.tsv` using
this tab-separated header and the same genetic map as the marker file.

```text
genetic_id	chrom	start_cm	end_cm
S08	1	2.5	18.0
```

For each affected pair, the report keeps the original analysis and adds
one that excludes sites in either person's runs after each marker selection.
Intervals include the start and exclude the end. The background stays
fixed. `roh_bin` describes the bin midpoint. Omitting `--roh` gives
`unassessed`, and a supplied file with no runs for a pair gives
`no_intervals`. Neither rules out homozygosity.

### Model and limits

The sibling model starts each autosome at the 1:2:1 proportions above.
For each parent independently, whether siblings inherited the same copy
changes with probability `(1 - exp(-0.04 d)) / 2` over a gap of `d` cM.
For `k` shared copies the mismatch probability is `b (1 - k/4)`, where
`b` is the regional background bounded to 0.005–0.495. The error checks
allow each sampled allele to flip independently. Both histories use the
same sites with a minimum spacing of 0.035 cM.

In the [Viking study](https://github.com/dgoldman0/adna-cross-site-kinship/tree/43a2dad7a065800ed05e144a86f7678b07ceb184/35_ibd2),
the model favored the recorded relationship for 25 of 25 first-degree
comparisons. At the Rumin brothers' marker positions, a probability
threshold of 0.80 recovered only 19.7% of simulated IBD2 length. The
command leaves tract boundaries, pedigree assignment and network decisions
to separate analyses.

## Python and provenance

```python
from pathlib import Path
from adaptive_kinship import IMPLEMENTATION, adaptive, panels

panel = panels.load_panel("panel.tsv", "panel.npz", "markers.snp")
fit, calls = adaptive.run(panel, Path("results/new-screen"))
print(IMPLEMENTATION, len(calls))
```

The command copies `implementation.tsv` to each output directory. Its
SHA-256 digest identifies the Python and native sources. The package
derives from the [archived adaptive screen](https://github.com/dgoldman0/adna-cross-site-kinship/tree/4a68a9e15f4f22676a75760375e699677a86081b/03_adaptive_kinship).
The historical pilot digest in the stability method table identifies the
origin of the two-state segment model. Both the model and the marker
selection code run from this installation. The pairwise pedigree functions
are available in `adaptive_kinship.pedigree_model`. Study-specific model
comparisons and simulations remain separate.
