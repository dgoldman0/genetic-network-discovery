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
