# Development Notes

## Configurable minimum tract and window length (default `12 cM`)

The portable `schema: 1` panel model (`genetic_network/model.py`) and all read-only graph commands (`expand`, `place`, `placements`, `calibrate`, `loci`, `pedigrees`, `reconsider`) already use each panel's own `min_cm` rather than forcing `12 cM`. Two places still hardcode `12 cM` and should become user-configurable while keeping `12 cM` as the conservative default:

1. **Automated return review (`genetic_network/review.py`):** `tract()` enforces `s.length >= 12` under `PROTOCOL = "reserved-autosomal-ibd1-v1"`. Preserve `reserved-autosomal-ibd1-v1` unchanged for backwards compatibility and add an opt-in configurable minimum tract length (default `12 cM`, bound explicitly in the protocol/return record and SQLite register) so `--returns` and `--observations` can ingest calibrated shorter segments (e.g. `8–12 cM`) directly rather than assembling exploratory panels offline.
2. **Adaptive Kinship stability window (`adaptive_kinship/stability_rules.py`):** `WIDTH = 1200` fixes the 20-seed marker-stability window at `12 cM`. Expose a user-settable window width (default `12 cM`, recorded in output manifests and checkpoint keys) for studies whose calibration supports shorter intervals.

**Motivation:** Empirical calibration on medieval Jewish cohorts (`jewish-genetics` Study 13) shows `12 cM` remains an appropriate conservative default for single-hop placement and cross-era screening (where shorter segments inflate geometric overlap), while calibrated `8–12 cM` segments add substantial verified signal under dual-carrier same-locus concordance and multi-carrier locus inspection.
