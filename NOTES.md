# Open Design Notes

This file tracks deferred design decisions and proposed engineering studies.
Implemented capabilities are documented in their canonical guides
([`GUIDE.md`](GUIDE.md), [`FORMAT.md`](FORMAT.md),
[`LINEAGE_SEARCH.md`](LINEAGE_SEARCH.md),
[`genetic_kinship/README.md`](genetic_kinship/README.md), and
[`tools/experimental/README.md`](tools/experimental/README.md)).

## Adaptive Kinship minimum tract and stability window (`12 cM` coupling)

`genetic_network` already uses each panel's `min_cm` for graph traversal and
supports opt-in `--min-tract-cm` protocols on automated returns and
observations ([`FORMAT.md`](FORMAT.md#returning-an-independent-measurement)).
Exposing a shorter stability window in `adaptive_kinship` remains deferred
pending pseudo-haploid calibration because four coupled gates interact:

1. `adaptive_kinship/segment.py` hardcodes `min_cm = 12.0` inside
   `run_pair_hmm()` (alongside `min_snps`, `min_llr`, and `STITCH_GAP_CM = 2.0`),
   discarding shorter tracts before location or stability checks see them.
2. `adaptive_kinship/location.py` hardcodes `MINIMUM = 1200` (and emits the
   `any_12` audit field), and `adaptive_kinship/stability.py` raises
   `ValueError` unless `WIDTH == MINIMUM`.
3. `adaptive_kinship/adaptive.py`'s `segment_support()` requires at least
   `50–80 cM` total coincident IBD (or `>= 25 cM` all + `>= 50 cM` TV) before
   `stability.py` enters the 20-draw loop. Lowering `WIDTH`, `MINIMUM`, and
   `min_cm` alone would only pick up extra `8–12 cM` tracts on already strongly
   related pairs, not single `8–12 cM` distant-relative tracts.
4. Any new threshold parameter must also enter
   `background_measures.fingerprint()`, `background/method.tsv`, `--replay`
   checks, and a regenerated `adaptive_kinship/implementation.tsv`
   (invalidating older background checkpoints).

Keep `Adaptive Kinship` at `12 cM` until pseudo-haploid shorter-tract
extraction and pair-level gating are explicitly calibrated.

## Review policy for flagged blank archive lineage records

`blank_archive()` in `genetic_network/lineages/evidence.py` intentionally
requires `not row["flags"]` so a supplemental BAM-derived `method="markers"`
observation cannot silently override an archive contamination or manual-call
warning.

In practice, non-biological archive clerical anomalies—such as a stray library
identifier in an archive manual-call column alongside `branch=null` and a
passing assessment—keep a clean BAM `markers` call gated at `finding="review"`
even though tree projection computes its branch relationships.

**Open decision:** either retain the unflagged-only rule (requiring clerical
flags to be resolved upstream in the source panel extract) or define an
explicit, provenance-pinned override record for reviewed non-biological archive
anomalies while keeping biological quality warnings non-overridable.

## Family masking in dense groups

Adaptive Kinship estimates a local mismatch baseline from each person's
third through eighth closest peers. The median of these six values depends
on the fifth and sixth neighbors. If both are close relatives, the
baseline can fall far enough to prevent the family from being masked.
Later passes also require a mismatch below 93.5% of the smaller local
baseline, even when the fitted population prediction supports masking.

A synthetic check used 96 profiles with unit mismatch ratios outside a
nuclear family, two unrelated parents and a ratio of 0.75 for each
parent–child or sibling pair. Every fold used 30,000 expected mismatches
for all markers and 6,000 for transversions, with overlap four times
the expectation. The original rule masked all 14 first-degree pairs with
four children and none of the 20 with five children. Removing the later
cutoff alone left the latter result unchanged. The first fit had already
absorbed the family into the population background.

Using neighbors nine through fourteen recovered all 20 pairs. In a
separate control with seven unrelated people assigned a within-group
ratio of 0.82, that rule also masked all 21 within-group comparisons.
These are constructed cases. The tradeoff needs tests on independent
families and on small, internally similar populations before changing the
default. The global performance work keeps the original masking rules.

The [full public panel fit](adaptive_kinship/PERFORMANCE.md#full-panel-first-degree-review)
also permits a check with the final predictions held fixed. In each
rotation, count each unordered pair once if its members belong to different
components, have positive training weight and pass the fitted deficit and
sampling error tests. Removing just the local cutoff on that pass would
add 3,984, 6,608 and 4,047 edges respectively. Joining those components
would increase the largest group from 14 to 297, 17 to 287 and 14 to
291 profiles. The calculation neither refits the trees nor establishes
which extra edges represent relatives.

## Archive-wide screening, cache reuse, and optional GPU/NPU acceleration

The experimental [global prescreen](tools/experimental/prescreen_benchmark/batching.md)
supports AMD and NVIDIA GPU counting with a configurable memory budget.
On the public 41-panel benchmark, faster decoding shortened the ordinary
Radeon screen from 312.47 to 217.99 seconds for 93,920,365 pairs. Both
GPU backends reproduced all 66 NumPy count checks. The complete Radeon
screen reproduced all five study files. The NVIDIA laptop also matched
NumPy end to end on a 1,024-profile subset.

[Adaptive Kinship 0.3.0](adaptive_kinship/PERFORMANCE.md) shares the GPU
runtime and counts diploid mismatches in genome-wide and regional windows.
Loading the same 13,706 profiles and computing all 18 genome-wide matrices
took 190.92 seconds with Radeon counting, down from 524.15 seconds with
the previous CPU implementation. The end-to-end stability comparison used
1,024 profiles. The [global fit comparison](adaptive_kinship/PERFORMANCE.md#global-background-and-named-reviews)
extends testing through first-degree review of nominated pairs on the full
archive. An exhaustive regional stability run on that archive remains
unmeasured. Preserve both continental and regional fits
in archive studies. In Study 5 the regional fit recovered 14 documented
pairs missed by the continental fit, and the continental fit recovered six
missed regionally.

### Prototype measurements

- **Cache reuse (`jewish-genetics/acceleration/04_reuse`):** Adding 78
  comparisons to 1,989 cached measurements took 6.67 seconds against 114.28
  seconds for a fresh medieval replay while reproducing all 33 tables. The
  saving depends on an existing cache and a fixed calibration background.
- **Bulk marker counting:** With 500 prepared references, counting overlapping
  markers and mismatches for 512,000 chromosome 22 pairs took a median of
  129.76 ms on one CPU worker, 17.95 ms on the Radeon GPU, and 21.02 ms on the
  NPU. The NPU matched the CPU across 130,658,000 checks on 22 autosomes and
  two marker sets (counting only).

### Next benchmarks

1. **Incremental searches:** The moments and global fit caches now support
   a different list of pairs on the same panel. Test window score reuse
   separately, bound to assays, marker masks, window definitions, fitted
   background and counting code. Refit calibration and recompute dependent
   scores when the panel changes. Keep graph traversal on the CPU.
2. **Remaining costs:** Measure CPU frequency weighting and the second pass
   that rebuilds regional factors for segment review. Compare any NPU counting
   prototype against the same diploid CPU and GPU controls.
3. **Segment review:** Profile the pairwise HMM and marker resampling
   separately (in Study 6, the 256-person genome-wide screen took 7.00 seconds
   and the exhaustive search took 54.79 seconds). Test GPU batches of
   independent pairs while preserving marker order within each chromosome, and
   benchmark independent pedigree simulations separately with fixed seeds.

Compare fresh builds, extensions, and repeat searches against a multithreaded
CPU baseline, measuring setup, transfers, peak memory, and total elapsed time.
Require exact counts, missingness masks, and replay outputs, including tract
boundaries and stability votes. Keep a CPU-only path and existing discovery
thresholds throughout; the distributed toolkit carries no accelerator
dependency.
