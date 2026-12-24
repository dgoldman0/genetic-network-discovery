# Experimental format-packing helpers (`tools/experimental/`)

This directory holds standalone, experimental conversion helpers that are **not**
packaged into the released `genetic-network-discovery`, `genetic-kinship`, or
`adaptive-kinship` wheels. They require only Python 3.10+ and NumPy, and keep
upstream archive curation (AADR `.anno`, Poseidon `.janno`, paper supplements,
and duplicate-skeleton review) outside the core toolkit as defined in
[SCOPE.md](../../SCOPE.md).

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
# 1. Pack a standalone pseudo-haploid PLINK 1.9 panel (e.g., forged via trident or plink):
python3 -B tools/experimental/pack_panel.py \
  --plink /path/to/cohort \
  --out work/packed_cohort

# 2. Harmonize a PLINK or EIGENSTRAT panel onto an existing target .snp map
#    (exact (chrom, bp) matching with A1/A2 polarity alignment; optional roster overlay):
python3 -B tools/experimental/pack_panel.py \
  --plink /path/to/cohort \
  --target-snp /path/to/target_1240k.snp \
  --roster /path/to/curated_roster.tsv \
  --out work/harmonized_cohort

# 3. Pack an EIGENSTRAT panel (text .geno, PACKEDANCESTRYMAP GENO, or TGENO):
python3 -B tools/experimental/pack_panel.py \
  --eigenstrat /path/to/cohort \
  --het-policy pseudo-haploid --seed 2026 \
  --out work/packed_eigenstrat
```

### Guardrails

- **Explicit heterozygote policy (`--het-policy`):** Defaults to `reject` so
  diploid heterozygotes (dosage `1`) cannot silently enter `Adaptive Kinship`'s
  pseudo-haploid screens (`0`/`2`/`3`). Pass `--het-policy missing`,
  `--het-policy pseudo-haploid --seed <int>`, or `--het-policy keep` explicitly
  when diploid calls are present.
- **Map units (`--bim-cm-units`):** Auto-detects Morgans (`<= 10`) versus
  centiMorgans (`> 10`, divided by `100`) on `.bim` column 3, and rejects
  all-zero genetic maps unless `--target-snp` supplies genetic positions.
- **Conservative harmonization:** With `--target-snp`, duplicate physical
  positions `(chrom, bp)` are dropped and strand flipping is **off** by default.
  Passing `--allow-strand-flip` enables non-ambiguous complement flips while
  dropping all `A/T` and `C/G` loci.

### Verification

```sh
python3 -B -m unittest discover -s tools/experimental -v
```
