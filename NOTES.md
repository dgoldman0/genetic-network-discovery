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

**Motivation and scope boundary:** Empirical calibration on medieval Jewish cohorts (`jewish-genetics` Study 13) shows `12 cM` remains an appropriate conservative default for single-hop placement and cross-era screening (where shorter segments inflate geometric overlap), while calibrated imputed diploid `8–12 cM` segments add substantial signal under dual-carrier same-locus concordance and multi-carrier locus inspection. Making `genetic_network`'s return/observation reader configurable lets calibrated imputed segments enter Discovery directly under an explicit protocol while keeping `Adaptive Kinship`'s pseudo-haploid HMM thresholds unchanged until separately calibrated.

---

## Multi-panel cross-sweep and Stage-2 pseudo-haploid validation candidates

Large cross-panel sweeps across the growing `genetic-networks` union (`adna-cross-site-kinship` Studies 46 and 49: `6,088` to `6,463` historical profiles, `17.39M` to `19.67M` AADR `2M` pairs) currently combine toolkit engines (`genetic_network.model.Panel`, `genetic_kinship` `fit_trio` / `fit_unordered_trio`, and `pedigree_model`) with study-local scripts because three repeated operations do not yet exist as packaged toolkit commands:

1. **Global multi-continental Stage-1 pre-screener & `22`-autosome duplicate guard (`adaptive_kinship`):**
   - `adaptive-kinship screen` is designed for single-region cohorts (`~50–1,500` people) using hierarchical local baselines and `20`-seed stability, and does not scale directly to `N >= 5,000` multi-continental matrices spanning divergent macro-regions.
   - A companion global pre-screen mode (single-pass BLAS `22`-chromosome GEMM accumulation, `3`-chromosome-fold out-of-fold low-rank symmetric SVD mismatch expectation for all SNPs and transversions with MAD calibration, and a full `22`-autosome cross-panel duplicate-skeleton audit) runs `19.67M` pairs in `~3 minutes` and feeds nominated leads into Stage-2 review without cross-study script chaining.

2. **Reusable Stage-2 nearest-peer pseudo-haploid validation bundle (`adaptive_kinship` / `genetic_kinship`):**
   - Across regional and cross-panel studies (`adna-cross-site-kinship` Studies 32–49), deep validation of pseudo-haploid leads has converged on one recurring pipeline: selecting `k = 30` nearest unrelated high-coverage non-minus peers in the low-rank SVD mismatch embedding (excluding known relatives and mutual peer relatives below `r = 0.94`), running the ungated `4`-way (`fwd/rev × all/tv`) two-state pHMM alongside `pedigree_model` (`all_c10`, `tv_c6`) and `genetic_kinship` pairwise degree ladders, testing every called tract against a `15`-peer (`135`-interval) unrelated null (`30` endpoint × peer + `105` peer × peer intervals), auditing `6`-class substitution balance, and running `22`-chromosome LOCO jackknifes.
   - Packaging this validation battery behind a single CLI/API entry point (with explicit peer provenance and seed pinning) would turn future study scripts into thin wrappers over the toolkit.

3. **Bulk all-vs-all cross-panel lineage sweeper (`genetic_network.lineages`):**
   - `genetic-network-lineages` is optimized for single-anchor (`--start`) and historical trio (`--trio`) queries. Enumerating all disjoint cross-panel Y-DNA and mtDNA matches (exact, nested ancestor/descendant, and exact dual-system `Y + mt`) within a birth-gap bound (`<= 180 yr`) across `6,463` people currently requires walking `projection.jsonl` directly with an inverted index.
   - Adding a read-only bulk cross-panel sweep mode (respecting union mappings, reviewed holds, and declared multi-origin projections) would keep large union lineage audits inside `genetic_network.lineages` with standard provenance hashes.

4. **Review policy for flagged blank archive placeholders alongside BAM `markers` calls (`genetic_network.lineages`):**
   - `blank_archive()` in `genetic_network/lineages/evidence.py` intentionally requires `not row["flags"]` so a supplemental BAM-derived `method="markers"` observation cannot silently override an archive contamination or manual-call warning.
   - In practice, non-biological archive clerical anomalies—such as `SB604.SG` carrying a stray Illumina library identifier (`SB604A2_S2_L002`) in AADR's manual Y column alongside `branch=null` and `ASSESSMENT=Pass`—keep a clean BAM `YFull` `markers` call (`J-ZS4306`, `support="supported"`) permanently gated at `finding="review"` even though tree projection computes its branch relationships.
   - Open design decision: either retain the current unflagged-only rule (requiring clerical flags to be resolved upstream in the source panel extract) or define an explicit, provenance-pinned override record for reviewed non-biological archive anomalies so biological quality warnings remain non-overridable.
