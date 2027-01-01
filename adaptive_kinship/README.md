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
Keep one writer per cache. Pair matrices grow quadratically with the
number of people.

## Reuse the global fit

For repeated work on the same panel, add `--fit-cache cache/fit.npz`
to each command, including `first-degree`. Use a separate file from
`--moments` and keep it outside the output and checkpoint directories.
The moments file saves genome-wide counting. The fit file saves the
population trees' predictions, uncertainty estimates and diagnostics.
Both files grow quadratically with the number of profiles.

The program checks the ordered panel inputs, exact genome-wide statistics
and implementation before using a saved fit. A mismatch requires a fresh
file. You can review different pairs against the same background. The
program still applies quality checks, ranks peers and measures the
requested chromosome windows. Changing panel membership changes the
model, even if the nominated people stay the same.

For large panels the CPU processes matrix rows in parallel when GCC
with OpenMP is available. Set `OMP_NUM_THREADS` for those loops and
the thread limit for your numerical library separately. The NumPy
fallback uses the same updates. Large tree splits use an iterative
eigensolver with a direct fallback for ambiguous or unconverged results.
The [benchmark](https://github.com/dgoldman0/genetic-network-discovery/blob/main/adaptive_kinship/PERFORMANCE.md)
reports comparisons with the earlier direct solver and the limits of
the numerical checks.

## GPU counting and regional memory

All four commands use NumPy by default. On Linux, add
`--count-backend cuda` for NVIDIA or `--count-backend rocm` for AMD.
For example, this runs the stability check on the synthetic panel above
with a 512 MiB GPU workspace and a fresh statistics cache.

```sh
adaptive-kinship stability --roster panel.tsv --archive panel.npz --snp markers.snp \
    --out results/gpu --moments cache/gpu.npz --workers 4 \
    --count-backend cuda --gpu-memory-mib 512 --pair-batch-size 65536
```

The package compiles the supplied kernel on the first visible GPU.
CUDA requires the NVIDIA driver and NVRTC with its builtins. The loader
checks the toolkit under `CUDA_PATH` or `CUDA_HOME`, the system library
paths, `/usr/local/cuda` and NVIDIA's NVRTC wheels. ROCm requires
`libamdhip64.so` and `libhiprtc.so` in the system library paths or under
`$ROCM_PATH/lib` (default `/opt/rocm/lib`). An unavailable requested backend
stops the run. The CPU path needs neither GPU runtime.

The GPU counts shared calls and mismatches for both marker sets. A shared
site with one or two heterozygous calls contributes half a mismatch.
The CPU still multiplies the overlap mask by the panel's frequency weights,
fits the background, selects peers and checks segments. All backends can
reuse the same `--moments` file for identical inputs. A cache hit skips
the genome-wide counts. Regional commands still calculate window counts.

Two controls address different memory costs.

* `--gpu-memory-mib` limits the counter's input, packing and result buffers.
  The default is 2,048 MiB. The counter limits its workspace to half of
  free device memory at startup even with a larger request. Driver and
  compiler allocations are additional. Smaller budgets split comparisons
  into more blocks and can increase transfers.
* `--pair-batch-size` sets the number of recipient pairs per regional
  peer-selection and correction batch (default 65,536). The stability,
  background and first-degree commands accept this setting. For larger
  screens, stability and background first score all eligible pairs,
  then rebuild window factors only for the pairs that need segment tests.
  Background includes the reference sample. Smaller runs keep factors
  during scoring and select the needed rows directly.

Host memory still depends on the panel. The genome-wide statistics alone
take `72 × N²` bytes for `N` primary profiles. The panel, model fit, sparse
peer lists, window products, 24-window score sums and retained factors
also use host memory. The [public benchmark](https://github.com/dgoldman0/genetic-network-discovery/blob/main/adaptive_kinship/PERFORMANCE.md) gives measured
costs and checks against the previous CPU implementation.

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
  0, 1 and 2 count copies of one allele. Use 3 for a missing genotype.
  For an aligned matrix, [`pack_dosage`](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md#pack-genotype-rows)
  preserves row and marker order and pads the final byte with 3.
  Include a scalar string `snp_sha256` to bind the archive to the marker
  file. Without it, the loader can check the width but cannot verify
  marker identity. Pickle loading is disabled.
  To [read selected markers](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md#read-selected-markers-from-a-large-panel)
  in blocks, store `packed_mat` uncompressed in row order and retain
  the archive and marker file digests.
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

Use the `first-degree` review command when independent evidence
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

For a pair with unphased diploid genotype probabilities,
[`cotterman_log_ratios`](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md#compare-diploid-sharing-at-a-marker)
compares zero, one and two copies shared by descent at each autosomal
marker. The genome-wide screen below uses the full panel to estimate its
background.

```python
from pathlib import Path
from adaptive_kinship import IMPLEMENTATION, adaptive, panels

panel = panels.load_panel("panel.tsv", "panel.npz", "markers.snp")
fit, calls = adaptive.run(panel, Path("results/new-screen"))
print(IMPLEMENTATION, len(calls))
```

To use the GPU for the same panel, pass a diploid counter to the screen.

```python
from adaptive_kinship import gpu

with gpu.counter("cuda", 512) as device:
    fit, calls = adaptive.run(panel, Path("results/gpu-screen"), counter=device)
```

`panels.moments` and `regional.regional_fit` also accept `counter=device`.
The latter returns factors for all requested pairs by default. Supply
`retain=lambda data: data["trigger"]` to keep just the triggered rows.
Then `factor_pairs` maps compact factor rows back to the original pair
indices.

The command copies `implementation.tsv` to each output directory. Its
SHA-256 digest identifies the Python, C, C++ and GPU sources. Replay
requires the original implementation. Upgrading from 0.2.0 preserves the
moments cache format and starts a separate set of background checkpoints.
The package derives from the [archived adaptive screen](https://github.com/dgoldman0/adna-cross-site-kinship/tree/4a68a9e15f4f22676a75760375e699677a86081b/03_adaptive_kinship).
The historical pilot digest in the stability method table identifies the
origin of the two-state segment model. Both the model and the marker
selection code run from this installation. The pairwise pedigree functions
are available in `adaptive_kinship.pedigree_model`. Study-specific model
comparisons and simulations remain separate.
