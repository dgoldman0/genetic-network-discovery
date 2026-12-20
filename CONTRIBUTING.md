# Contributing to Genetic Network Discovery

Maintenance is best-effort. Independent forks and adaptations are welcome under the [MIT License](LICENSE).

## Scope and Architecture

- **Stdlib-only core (`genetic_network/`):** Keep the core package domain-agnostic and free of third-party runtime dependencies (`Python >= 3.10`, standard library only, matching [`pyproject.toml`](pyproject.toml)).
- **Separate domain applications:** Keep study-specific panels, provenance tables, and replay fixtures under `applications/<name>/` rather than hardcoding study identifiers, thresholds, or datasets into `genetic_network/`.
- **Public data only:** Include only strictly public datasets cited by accession/DOI with SHA-256 provenance. Never commit personal or private genomes, local SQLite work registers (`work/`), or host-specific file paths.

## Schema and Compatibility

- Follow [`FORMAT.md`](FORMAT.md) and [`PEDIGREES.md`](PEDIGREES.md) for JSONL panel records, optional pedigree evidence files, and read-only CLI behavior.
- Preserve canonical JSONL digest stability and backwards-compatible reading of `schema: 1` panels. Any format change in [`genetic_network/model.py`](genetic_network/model.py) should note compatibility with downstream readers (such as `genetic-networks/schema_v1.py`).
- Keep read-only commands (`placements`, `reconsider`, `calibrate`, `genetic_network.pedigrees`) strictly free of side effects on panels or SQLite state files.

## Verification Before Opening a PR

Run from the repository root with Python 3.10+:

```sh
python3 -B verify.py
```

When changing imported application tables, also run the source-rebuilding check against the pinned study repository:

```sh
python3 -B verify.py --source /path/to/source-study
```
