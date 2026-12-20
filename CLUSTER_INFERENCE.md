# Proposed Cluster-Wide Joint Relationship and Dating Inference

This proposal is unimplemented. It leaves the canonical [panel schema](FORMAT.md),
the SQLite register, the expansion and placement queues, and the existing
read-only [pedigree commands](PEDIGREES.md) unchanged.

## Motivation and scope

The current toolkit separates graph-wide discovery from local relationship
inference. Multi-intermediary search (`--chains`) and calendar compatibility
already use an entire connected component, whereas degree estimation remains
largely pairwise, joint pedigree scoring operates on three individuals at a
time (`--trio`), and local haplotype dating operates on a single shared locus
without surrounding genome-wide kinship.

Generalizing three-person joint inference to connected clusters of four or more
individuals combines four constraints that separate pairwise checks discard:

1. **Metric and triangle consistency across uncertain degrees:** Pairwise
   3rd–6th degree estimates carry wide segment-length variance and frequently
   yield zero called tracts. Evaluating all pairs inside a cluster together
   constrains compatible degree assignments.
2. **Multi-locus chromosome-copy parity:** Each diploid individual carries two
   homologous chromosome copies at any locus. Checking shared-copy versus
   opposite-copy support across overlapping triads inside a cluster imposes a
   two-coloring consistency constraint across chromosomes, helping separate
   maternal and paternal lines even when direct outer pairs share no called
   segment.
3. **Joint chronological and uniparental propagation:** Integrating uniform
   birth-year convolutions (burial range and age at death), biological sex, and
   uniparental markers (mtDNA, Y-DNA) over an entire component prunes
   incompatible generational directions and can narrow implied birth intervals.
4. **Multi-locus cluster dating:** Single-locus haplotype dating is limited by
   intrinsic recombination variance even when breakpoint positions are known.
   Combining segment counts, lengths, pairwise mismatch deficits, and burial
   dates across multiple chromosomes and multiple relatives inside a cluster
   increases the effective number of recombination events—where multi-locus
   sharing actually exists.

Two biological limits stay explicit in this design. First, founder-bottlenecked
and endogamous populations frequently connect individuals through multiple
distant paths rather than a single tree, so a solver must account for
background sharing and report credible equivalence sets rather than forcing one
point pedigree. Second, tightening an ancient cluster's internal genealogy
cannot by itself overcome single-locus recombination noise when a living group
connects to that cluster through only one short shared interval.

## Two-repo contract and zero-dependency boundary

Consistent with [DESIGN.md](DESIGN.md) and [PEDIGREES.md](PEDIGREES.md),
cluster inference is split across a strict data boundary:

- **Measurement provider (external study / worker):** Extracts and caches
  compact, release-bound sufficient-statistics tables from public genotypes or
  alignments, supplies cohort-matched background distributions, and runs
  simulation calibration benchmarks.
- **Discovery and inference library (`genetic_network`):** Remains pure Python
  3.10+ standard library and read-only. A future read-only subcommand (for
  example, `python3 -m genetic_network.pedigrees PANEL --cluster ...`) would
  consume `panel.jsonl`, optional `--evidence` and `--dates` overrides, and
  cached sufficient-statistics tables, emitting ranked credible equivalence
  classes, copy-parity diagnostics, and implied birth-year bounds without
  mutating panels or registers.

## Two-stage solver architecture

Enumerating all diploid pedigrees with unsampled ancestors across an
unconstrained 8–15 person cluster is combinatorially intractable. The proposed
solver avoids full tree enumeration by splitting inference into two stages:

1. **Stage A — Nuclear-block collapse and hard pruning:**
   - Group high-confidence first-degree edges (`parent_child` and `full_sibling`
     relationships supported by measurements, identity checks, sex, and
     uniparental compatibility) into compact nuclear-family blocks, reducing a
     10–20 person component to a small set of coarse blocks.
   - Keep uncertain or conflicting edges uncollapsed and record identity holds
     or contradictory dates as explicit exclusions.
   - Construct the overlapping-interval triad graph across chromosomes so
     shared-copy versus opposite-copy compatibility can be tested on every
     shared locus.
2. **Stage B — Factor-graph scoring and credible sets:**
   - Score candidate inter-block configurations by combining (a) pairwise
     genome-wide and segment sufficient statistics, (b) three-person joint
     allele likelihoods across overlapping triads, (c) two-color chromosome-copy
     parity constraints, (d) joint birth-year convolution likelihoods
     (`log_dates`) and sex/uniparental feasibility, and (e) a cohort-matched
     multi-path background residual calibrated from unrelated pairs in the same
     stratum.
   - Use deterministic beam search or factor-graph message passing over the
     collapsed block graph rather than exhaustive enumeration.
   - Report all configurations within a pre-registered log-likelihood margin as
     an equivalence set (explicitly displaying ties such as paternal uncle
     versus paternal half-brother) alongside leave-one-chromosome-out stability
     and all-marker versus transversion agreement.

## Release-bound sufficient-statistics cache contract

Separating sufficient-statistics accumulation from pedigree search allows
hundreds or thousands of candidate cluster topologies, edge holdouts, and
calendar overrides to be scored against kilobytes of cached integer counts
rather than rescanning genome-wide genotypes.

All cached tables are tab-separated, bound on every row to the canonical
`panel.jsonl` SHA-256 `release` digest, and record the marker panel (`all`,
`tv`), coordinate map, and input checksum manifest:

- **`pair_stats.tsv`:** Unordered pair `(a, b)`, marker mode, chromosome or
  window ID, jointly called site count `N_ij`, mismatch count `D_ij`,
  frequency-weighted expectation sum, and called segment lengths.
- **`triad_stats.tsv`:** Ordered triple `(a, b, c)` (with pivot `b`), marker
  mode, chromosome or overlapping window ID, and exact integer contingency
  counts across jointly observed genotype states (preserving zero-overlap and
  missingness masks).
- **`background_stats.tsv`:** Stratum- and coverage-matched non-kin reference
  distributions for pairwise deficits, triad log-likelihood margins, and
  multi-path background sharing.
- **`sim_calibration.tsv`:** Frozen simulation calibration grids keyed by
  `(release, cluster_signature, seed)` when evaluating multi-locus dating or
  topology recovery rates.

A change to the panel digest, marker filter, or sample assay invalidates the
corresponding cache key automatically.

## Where caching, CPU, GPU, and NPU might—and might not—help

Hardware acceleration should be applied selectively where arithmetic structure
and reproducibility justify it, keeping the core `genetic_network` package free
of accelerator dependencies:

| Stage | Compute pattern | Caching | CPU (Python / C++) | GPU | NPU (`INT8 -> INT32`) |
|---|---|---|---|---|---|
| **1. Nuclear-block collapse & copy-parity graph** | Small sparse graph (`4–25` nodes), irregular branching | Minor benefit (`< 5 ms`) | **Primary choice** (stdlib Python in `genetic_network`) | **Unlikely to help** (launch latency exceeds compute) | **Not suited** (branchy graph logic, not dense integer GEMM) |
| **2. Pairwise & 3-way allele sufficient statistics** | Dense integer counting over `{0, 1, 2, missing}` across `10^4–10^5` SNPs | **Highest leverage** (reuse counts across topology searches, edge holdouts, and date overrides) | Strong default for isolated small clusters (`< 30` triads) | **May help** for large cohort / reference-pool precomputation (exact integer counts only; keep float weights on CPU) | **May help at cohort scale** — fixing pivot `b`'s pseudo-haploid state (`g_b in {0, 2}`) expresses all `(a, c)` 3-way counts as exact `INT8 -> INT32` matrix products; **not worth dispatch overhead** for a single small cluster |
| **3. Calendar birth-year convolution & tree DP** | Short 1D integer/float convolutions (`100–300` yr spans) and tree DP | **Useful** (cache per-person birth PMFs and pairwise lag tables per panel + `--dates` hash) | **Primary choice** (exact, reproducible, milliseconds per tree) | **Unlikely to help** for single clusters; marginal even in batches | **Not suited** (variable lag bounds, floating-point log sums) |
| **4. Joint pedigree scoring & belief propagation** | Floating-point `log-sum-exp` over compact cached counts | **High leverage** (scores kilobytes of counts, preserving byte-exact replay) | **Primary choice** (deterministic float order; multi-core C++ if large) | **Uncertain / cautious** — useful only for huge batched ensembles (`10^5+` topologies), with care for floating-point reduction-order drift | **Not suited** (nonlinear `log`/`exp` and irregular factor graphs) |
| **5. Multi-locus dating & calibration simulations** | Embarrassingly parallel Monte Carlo recombination / pedigree draws (`10^5+`) | **High leverage** (freeze calibration grids by `(release, cluster_signature, seed)`) | Good up to `~50k` compiled C++ draws | **Strongest GPU candidate** — batched crossover and pedigree simulations using per-draw deterministic RNG (e.g., SplitMix64 / Philox) | **Not suited** for exact likelihood simulation (relevant only to neural amortized estimators, which trade away transparent exact likelihoods) |

### Determinism and reproducibility rules

1. **Exact integer boundary on accelerators:** Any NPU or GPU path used by an
   external measurement provider computes exact integer overlap, mismatch, or
   contingency counts only, audited for zero discrepancies against an
   independent CPU reference across all autosomes and marker sets.
2. **Deterministic floating-point reduction:** Frequency-weighted expectations,
   pedigree log-likelihoods, and calendar `log_dates` remain in deterministic
   CPU arithmetic unless a GPU kernel preserves identical per-draw reduction
   order and passes byte-exact replay checks.
3. **Explicit fallback:** Every cached or accelerated workflow must reproduce
   the same output tables on CPU alone from the canonical inputs.

## Pre-registered validation gates before implementation

Before adding cluster-wide scoring to production search queues or altering any
ranking rule, a prototype measurement study should pass four offline tests on
already-public cohorts:

1. **Known-truth multi-generation holdouts:** Mask recorded edges and degrees
   in well-characterized multi-generation archaeological families (such as
   Vienna Basin and Mariana Islands components) and compare pairwise, trio, and
   cluster-wide inference on identical markers. Measure credible-set shrinkage,
   true-pedigree coverage, and degradation under low marker overlap.
2. **Sparse cross-site component test:** Evaluate multi-site clusters with
   ambiguous 2nd–4th degree links and archaeological date intervals (such as
   the five-site Lake Sevan cluster) to test whether joint constraints preserve
   known ties while rejecting incompatible sides or chronologies.
3. **Endogamy and multi-path stress test:** Test founder-bottlenecked networks
   (such as medieval Erfurt–Tàrrega) to check whether the cohort-matched
   background residual prevents false single-tree overconfidence and separates
   true local sharing from background relatedness.
4. **Multi-locus dating recovery threshold:** Before reporting any cluster age
   estimate on real genomes, require simulated balanced accuracy and per-class
   recovery to clear pre-registered thresholds on matched marker density,
   reporting undated results explicitly whenever single-locus or sparse-cluster
   variance remains too wide.
