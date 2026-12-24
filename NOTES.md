# Development Notes

## Configurable minimum tract and window length (default `12 cM`)

The portable `schema: 1` panel model (`genetic_network/model.py`) and all read-only graph commands (`expand`, `place`, `placements`, `calibrate`, `loci`, `pedigrees`, `reconsider`) already use each panel's own `min_cm` overlap threshold rather than forcing `12 cM`. Where `12 cM` is hardcoded differs sharply in scope and coupling between `genetic_network` and `adaptive_kinship`:

1. **Automated return and observation review (`genetic_network` — implemented as opt-in `--min-tract-cm`):**
   - `reserved-autosomal-ibd1-v1` remains frozen at `>= 12 cM` for full backwards compatibility with existing panels, observation files, SHA-256 filenames, SQLite registers, and archived replays.
   - Because the reserved-marker `out_*` background counts are defined outside a pair's eligible tracts (`FORMAT.md`), changing the minimum tract length defines a distinct measurement contract rather than a post-hoc filter. Opt-in non-default thresholds use a canonical parameterized protocol string (`reserved-autosomal-ibd1-min<X>cm-v1`, e.g. `reserved-autosomal-ibd1-min8cm-v1`), keeping the `12 cM` default mapped to `reserved-autosomal-ibd1-v1`.
   - The active protocol propagates through `review.py` (protocol parsing and `tract()`), `observations.py` (whole-pair identity and SHA-256 filename separation), `workflow.py` / `automation.py` / `coordinator.py` (`queue.tsv` and worker `pairs.tsv`), and `journal.py` (register-level protocol binding so one SQLite register cannot mix thresholds, while read-only `snapshot()` commands—`placements`, `calibrate`, `reconsider`—read registers under their bound protocol automatically). Marker count floors (`in_n >= 30`, `in_tv >= 6`) remain unchanged.

2. **Adaptive Kinship tract extraction and stability window (`adaptive_kinship` — deferred pending pseudo-haploid calibration):**
   - Exposing a shorter stability window is not isolated to `WIDTH = 1200` in `adaptive_kinship/stability_rules.py`. Four coupled gates interact:
     1. `adaptive_kinship/segment.py` hardcodes `min_cm = 12.0` inside `run_pair_hmm()` (alongside `min_snps`, `min_llr`, and `STITCH_GAP_CM = 2.0`), discarding shorter tracts before location or stability checks see them.
     2. `adaptive_kinship/location.py` hardcodes `MINIMUM = 1200` (and emits the `any_12` audit field), and `adaptive_kinship/stability.py` raises `ValueError` unless `WIDTH == MINIMUM`.
     3. `adaptive_kinship/adaptive.py`'s `segment_support()` requires at least `50–80 cM` total coincident IBD (or `>= 25 cM` all + `>= 50 cM` TV) before `stability.py` enters the 20-draw loop. Lowering `WIDTH`, `MINIMUM`, and `min_cm` alone would only pick up extra `8–12 cM` tracts on already strongly related pairs, not single `8–12 cM` distant-relative tracts.
     4. Any future parameter must also enter `background_measures.fingerprint()`, `background/method.tsv`, `--replay` checks, and a regenerated `adaptive_kinship/implementation.tsv` (invalidating older background checkpoints).
   - Keep `Adaptive Kinship` at `12 cM` until pseudo-haploid shorter-tract extraction and pair-level gating are explicitly calibrated.

**Motivation and scope boundary:** Empirical calibration on medieval Jewish cohorts (`jewish-genetics` Studies 13 and 14) shows `12 cM` remains an appropriate conservative default for single-hop placement and cross-era screening (where shorter segments inflate geometric overlap), while calibrated imputed diploid `8–12 cM` segments add substantial signal under dual-carrier same-locus concordance and multi-carrier locus inspection. Making `genetic_network`'s return/observation reader configurable lets calibrated imputed segments enter Discovery directly under an explicit protocol while keeping `Adaptive Kinship`'s pseudo-haploid HMM thresholds unchanged until separately calibrated. Dual-carrier same-locus concordance and matched-block reassignment calibration are now implemented directly in `genetic_network.concordance` (`genetic-network concordance`), matching Study 14's archived Erfurt–Tàrrega sensitivity tables bit for bit while staying pure stdlib and strictly read-only.

---

## Multi-panel cross-sweep and Stage-2 pseudo-haploid validation candidates

Large cross-panel sweeps across the growing `genetic-networks` union (`adna-cross-site-kinship` Studies 46 and 49: `6,088` to `6,463` historical profiles, `17.39M` to `19.67M` AADR `2M` pairs) currently combine toolkit engines (`genetic_network.model.Panel`, `genetic_kinship` `fit_trio` / `fit_unordered_trio`, and `pedigree_model`) with study-local scripts because three repeated operations do not yet exist as packaged toolkit commands:

1. **Global multi-continental Stage-1 pre-screener & uniform-mask `22`-autosome duplicate guard (`tools/experimental/prescreen_global.py` — experimental implementation ready; promotion to `adaptive_kinship` deferred):**
   - Implemented as an archive-agnostic helper in `tools/experimental/prescreen_global.py` (single-pass BLAS `22`-chromosome GEMM, `3`-fold out-of-fold low-rank symmetric SVD with duplicate-hold masking and MAD calibration, uniform-overlap-mask `22`-autosome duplicate guard for mixed `1240K ∩ 2M` density bundles, and reusable `embedding.npz` export) so `adaptive_kinship/implementation.tsv` background digests remain unchanged while iterating.

2. **Reusable Stage-2 nearest-peer pseudo-haploid validation bundle (`tools/experimental/stage2_validate.py` — experimental implementation ready):**
   - Implemented as a decoupled, parameterized diagnostic runner in `tools/experimental/stage2_validate.py` (pure-NumPy nearest-`k` SVD peer selection with peer provenance, ungated `4`-way `fwd/rev × all/tv` pHMM, `6`-class substitution balance, and `15`-peer unrelated segment null checks, plus opt-in `--with-pedigree-model` and `--with-genetic-kinship [--loco]` hooks keeping the packaged wheels independent). Companion curated-table `schema: 1` JSONL serialization and `ancIBD` → `loci --screens` formatting live in `tools/experimental/format_network.py`.

3. **Bulk all-vs-all cross-panel lineage sweeper (`genetic_network.lineages` — implemented via `sweep()` / `--sweep`):**
   - Added as a read-only inverted-index sweep mode (`genetic_network.lineages.sweep`, CLI `--sweep` with `--max-gap`, `--exact-only`, and `--cross-panel`) preserving exact evidentiary parity with `report()`, union mappings, holds/masks, declared multi-origin projections, and standard provenance digests, emitting `matches.tsv`, `dual.tsv`, `counts.tsv`, and `network_counts.tsv`.

4. **Review policy for flagged blank archive placeholders alongside BAM `markers` calls (`genetic_network.lineages`):**
   - `blank_archive()` in `genetic_network/lineages/evidence.py` intentionally requires `not row["flags"]` so a supplemental BAM-derived `method="markers"` observation cannot silently override an archive contamination or manual-call warning.
   - In practice, non-biological archive clerical anomalies—such as `SB604.SG` carrying a stray Illumina library identifier (`SB604A2_S2_L002`) in AADR's manual Y column alongside `branch=null` and `ASSESSMENT=Pass`—keep a clean BAM `YFull` `markers` call (`J-ZS4306`, `support="supported"`) permanently gated at `finding="review"` even though tree projection computes its branch relationships.
   - Open design decision: either retain the current unflagged-only rule (requiring clerical flags to be resolved upstream in the source panel extract) or define an explicit, provenance-pinned override record for reviewed non-biological archive anomalies so biological quality warnings remain non-overridable.

---

## Archive-wide screening, cache reuse and optional GPU/NPU acceleration

**Proposed performance study for Adaptive Kinship.** Use the 22-panel sweep in
`adna-cross-site-kinship` Study 49 as a starting workload. Its genome-wide
screen covered 19,672,128 pairs among 6,273 people with AADR genotypes.
Time that screen separately from segment review. For an archive-wide search,
process pairs in blocks across panel boundaries and retain regional fits.
In Study 5, regional fits recovered 14 documented pairs missed by the
continental fit, and the continental fit recovered six missed regionally.

### What the prototypes measured

In `jewish-genetics/acceleration/04_reuse`, adding 78 comparisons to 1,989
cached measurements took 6.67 seconds against 114.28 seconds for a fresh
medieval replay. Both reproduced all 33 tables. The saving depends on an
existing cache and a fixed calibration background.

With 500 references already prepared, counting overlapping markers and
mismatches for 512,000 chromosome 22 pairs took a median of 129.76 ms on
one CPU worker, 17.95 ms on the Radeon GPU and 21.02 ms on the neural
processing unit (NPU). The NPU matched the CPU in 130,658,000 checks across
22 autosomes and two marker sets. These timings cover counting alone.

### What to benchmark next

1. **Incremental searches.** Cache counts and window scores separately.
   Bind counts to the assays, marker masks, window definitions and counting
   code. Refit calibration and recompute dependent scores when the background
   changes. Keep graph traversal on the CPU.
2. **Bulk counts.** Test optional GPU and NPU integer products in
   `panels.moments` and `regional.window_stats` for all markers and
   transversions. Keep frequency weighting and score reductions on the CPU
   to preserve rounding order.
3. **Segment review.** Profile the pairwise hidden Markov model (HMM) and
   marker resampling separately. In Study 6, the 256-person genome-wide
   screen took 7.00 seconds and the exhaustive search took 54.79 seconds.
   The difference includes several operations. Test GPU batches of
   independent pairs while preserving marker order within each chromosome.
   Benchmark independent pedigree simulations separately with fixed seeds.

Compare fresh builds, extensions and repeat searches against a multithreaded
CPU baseline. Include setup, transfers, peak memory and total elapsed time.
Require exact counts, missingness masks and replay outputs, including tract
boundaries and stability votes. Keep a CPU-only path and existing discovery
thresholds throughout. The distributed toolkit has no accelerator dependency.

---

## Experimental local phase review (`genetic_kinship.phase_review` v0, implemented)

**Standalone pure-NumPy implementation:** Implemented according to the accepted
design in [`genetic_kinship/PHASE_REVIEW_PLAN.md`](genetic_kinship/PHASE_REVIEW_PLAN.md)
(grounded in `adna-cross-site-kinship` Study 40 `c1caf83`).

Key implementation boundaries and Study 40 review fixes carried into v0:

1. **Isolated pure-NumPy subpackage:** Register `genetic_kinship.phase_review`
   (`__init__.py`, `validate.py`, `model.py`, `evidence.py`, plus
   `tests/test_phase_review.py`) in `genetic_kinship/pyproject.toml` requiring
   only Python 3.10+ and NumPy 1.23+ (no compiler, no `genetic_network`, and no
   study checkout), leaving existing `genetic_kinship` CLI/API surfaces untouched.
2. **Dedicated strict validator (`validate.py`):** Require typed observation
   wrappers (`PhasedDiploid`, `UnphasedDiploid`, `SingleAllele`) for layouts
   `PDS`, `PSS`, `PDDS`, and `PPS`, `marker_stage="unspaced"`, explicit `-1` /
   boolean missingness (rejecting legacy single-allele missing code `2` and
   half-missing phased pairs), external reference allele floors (`>= 14`
   default), phase-block continuity checks across **every** phased column (`P0`
   and `P1` in `PPS`), and pre-thinning `holdout_mask` exclusion.
3. **Four numerical fixes carried over from Study 40 code review (`model.py`):**
   - Guard `0.0 < error < 0.5` and replace unbounded `@lru_cache(None)` on the
     99-point frequency LUT with `@lru_cache(maxsize=16)` to bound RAM during
     error-sensitivity sweeps.
   - Expose per-bin orientable sharing mass (`bin_orientable`) alongside
     `bin_common` and suppress `bin_col0` when orientable support is absent
     rather than returning `0.5`.
   - Fix `fhmm()` under `PPS` to compute per-phased-person switch posteriors
     (`exp_switches_by_person`, `s_cut_by_person`, `exp_switches_total`) rather
     than `P0`-only `flip0`, while retaining `exp_switches_p0` / `s_any_p0` for
     exact Study 40 replay parity.
   - Pin Study 40 replay (`study40_replay_config(layout)`) to frozen
     `CALIBRATION.md` cutoffs (`theta_conf = 0.55`, `theta_tv = 0.05`,
     layout-specific `tau` and rates, `0.01 cM` per-class hash-bin thinning)
     rather than the older `(0.70, 0.10)` function defaults, paired with an
     unscaled default review profile (`tau = 1.0`, `calibrated = False`).
4. **Separate reporting, abstention, and held-out het review (`evidence.py`):**
   Keep event support, location (`model_estimate`, noting `75.9–89.9%` empirical
   coverage of nominal 90% intervals), side, ordering, and focal-copy orientation
   distinct; emit open flank bounds (`open_left` / `open_right`) and
   model-disagreement / identifiability flags (`phased_dropout_unidentifiable`,
   `coincident_opposite_copy`, `coincident_ordering_unidentifiable`,
   `germline_recombination_ambiguous`, `multi_switch_mimic`); and select a
   held-out heterozygous allele only when sharing, orientable mass, and
   directional confidence all meet support floors without refitting partner calls.
