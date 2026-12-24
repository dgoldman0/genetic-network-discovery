# Experimental format-packing and Poseidon helpers (`tools/experimental/`)

This directory holds standalone, experimental conversion helpers that are **not**
packaged into the released `genetic-network-discovery`, `genetic-kinship`, or
`adaptive-kinship` wheels. They require only Python 3.10+ and NumPy (zero
third-party YAML or bioinformatics dependencies), keeping upstream archive
curation outside the core toolkit as defined in [SCOPE.md](../../SCOPE.md).

## `poseidon_to_roster.py` — Poseidon package metadata & pre-flight adapter

Reads a Poseidon package (`POSEIDON.yml` + `.janno` + optional `.ssf` and
`.bib`, supporting Poseidon v2.x and v3.x) or a standalone `.janno` file,
validates Poseidon's declared `*ChkSum` MD5 digests, and writes:

- `roster.tsv` — curated roster ready for `pack_panel.py --roster` (with UDG
  `tv_only_guard`, sex-aware contamination flags, date bounds, and QC flags)
- `excluded.tsv` — rows filtered below `--min-snps`
- `relations.tsv` — deduplicated pairwise controls parsed from `Relation_To` /
  `Relation_Degree` / `Relation_Type`
- `sequencing_runs.tsv` — parsed `.ssf` ENA/SRA run metadata (when present)
- `poseidon_manifest.tsv` — package provenance, `.bib` DOIs, MD5/SHA-256 hashes,
  and metadata-sparsity audit counts (highlighting fields needing paper
  supplements)
- `identity_audit.tsv` — pre-flight overlap check against an optional
  `--catalog` release directory (`merged.jsonl`, `identities.tsv`, regional
  rosters)
- `lineage_lint.tsv` — pre-flight Y/mt notation check against an optional
  `--trees` (`trees.tsv`) reference tree

### Example

```sh
python3 -B tools/experimental/poseidon_to_roster.py \
  --package /path/to/2026_Cohort \
  --min-snps 20000 \
  --catalog /path/to/genetic-networks/current \
  --trees /path/to/genetic-networks/current/context/merged/trees.tsv \
  --out work/cohort_meta
```

## `pack_panel.py` — PLINK 1.9 / EIGENSTRAT to `Adaptive Kinship` bundle

Converts standard PLINK 1.9 SNP-major (`.bed`/`.bim`/`.fam`) or EIGENSTRAT
(`.geno`/`.snp`/`.ind`, auto-detecting text `.geno`, binary `PACKEDANCESTRYMAP`
`GENO`, and transposed binary `TGENO`) into `Adaptive Kinship`'s three-file
input bundle:

- `panel.tsv` — roster (`genetic_id`, `master_id`, `role`, plus optional columns)
- `markers.snp` — chromosome-sorted EIGENSTRAT genetic map in Morgans
- `panel.npz` — 2-bit MSB-first `packed_mat`, Unicode `genetic_id`, and `snp_sha256`
- `pack_manifest.tsv` — SHA-256 checksums plus marker alignment and genotype counts

### Examples

```sh
# 1. Pack a standalone pseudo-haploid PLINK 1.9 panel:
python3 -B tools/experimental/pack_panel.py \
  --plink /path/to/cohort \
  --out work/packed_cohort

# 2. Harmonize a Poseidon PLINK or EIGENSTRAT panel onto a shared target .snp map
#    with the roster emitted by poseidon_to_roster.py:
python3 -B tools/experimental/pack_panel.py \
  --plink /path/to/2026_Cohort/2026_Cohort \
  --target-snp /path/to/target_1240k.snp \
  --roster work/cohort_meta/roster.tsv \
  --out work/packed_cohort

# 3. Pack an EIGENSTRAT panel (text .geno, PACKEDANCESTRYMAP GENO, or TGENO):
python3 -B tools/experimental/pack_panel.py \
  --eigenstrat /path/to/cohort \
  --het-policy pseudo-haploid --seed 2026 \
  --out work/packed_eigenstrat
```

## `merge_panels.py` — Combine packed bundles on a shared `snp_sha256` grid

Stacks two or more packed `Adaptive Kinship` bundles (for example, one or more
Poseidon cohorts plus an existing `AADR` anchor bundle) that share a
byte-identical `markers.snp` grid into a single `panel.tsv` / `markers.snp` /
`panel.npz` / `merge_manifest.tsv` bundle:

```sh
python3 -B tools/experimental/merge_panels.py \
  --bundle work/packed_cohort \
  --bundle work/packed_aadr_anchors \
  --labels cohort,aadr_anchors \
  --out work/merged_screen_bundle
```

## Guardrails

- **Poseidon checksum & sex-aware QC (`poseidon_to_roster.py`):** Fails closed
  on `POSEIDON.yml` `*ChkSum` MD5 mismatches unless `--no-verify-checksums` is
  set, ignores diploid female `ANGSD` X-chromosome values rather than emitting
  false contamination warnings, flags `UDG = minus` libraries (`tv_only_guard=1`),
  and flags missing calibrated dates without fabricating calendar bounds from
  uncalibrated radiocarbon BP values.
- **Explicit heterozygote policy (`pack_panel.py --het-policy`):** Defaults to
  `reject` so diploid heterozygotes (dosage `1`) cannot silently enter
  `Adaptive Kinship`'s pseudo-haploid screens (`0`/`2`/`3`). Pass
  `--het-policy missing`, `--het-policy pseudo-haploid --seed <int>`, or
  `--het-policy keep` explicitly when diploid calls are present.
- **Map units (`pack_panel.py --bim-cm-units`):** Auto-detects Morgans (`<= 10`)
  versus centiMorgans (`> 10`, divided by `100`) on `.bim` column 3, and rejects
  all-zero genetic maps unless `--target-snp` supplies genetic positions.
- **Conservative harmonization (`pack_panel.py --target-snp`):** Drops duplicate
  physical positions `(chrom, bp)` and keeps strand flipping **off** by default.
  Passing `--allow-strand-flip` enables non-ambiguous complement flips while
  dropping all `A/T` and `C/G` loci.
- **Fail-closed merging (`merge_panels.py`):** Rejects mismatched `snp_sha256`
  grids, duplicate `genetic_id` rows (unless `--on-duplicate-id keep-first` is
  passed), and duplicate `PRIMARY` `master_id` values across distinct profiles.

## Verification

```sh
python3 -B -m unittest discover -s tools/experimental -v
```
