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
