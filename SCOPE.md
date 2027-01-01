# Scope

Genetic Network Discovery covers the middle layer of ancient-DNA kinship
analysis: structure-aware pair screening on prepared pseudo-haploid genotypes,
portable haplotype networks with read-only navigation, and joint multi-person
inheritance checks on sparse single-allele markers. Each package owns a
focused stage and connects through versioned files with external specialist
tools upstream and downstream.

The toolkit supplies reusable methods, file formats, worked examples and
independent tests. Research projects own the workflows and evidence for
their particular questions. The studies already in `applications/` remain
available for reproducibility until migration. New studies and follow-ups
belong in their own repositories. The [contribution guide](CONTRIBUTING.md#what-belongs-in-the-toolkit)
explains how to separate a reusable feature from the study that prompted it.

## Supported commands and experimental methods

The [source tools](tools/README.md) support panel preparation, cohort
selection, screening and review from a checkout. The three installed
packages remain independent. Support covers documented inputs, commands,
outputs and regression tests. Review commands report measurements and
competing explanations. The study establishes whether those measurements
support a relationship.

The backward snowballing protocol, local phase inference and parental
reconstruction remain experimental. They require separate controls and
never determine the automatic search order.

## What each package owns

| Package | Responsibility | Primary inputs and outputs |
|---|---|---|
| [`Adaptive Kinship`](adaptive_kinship/README.md) | Cross-fits population structure on held-out chromosomes, screens genome-wide sharing, tests 20-seed `12 cM` segment stability and ranks pairs against matched peers. For nominated first-degree pairs it can compare full siblings with a parent and child. | Prepared pseudo-haploid genotype panel, roster, genetic map and optional external runs of homozygosity → review tables, identity flags and reproducible segment intervals |
| [`Genetic Network Discovery`](GUIDE.md) | Reads and checks canonical `schema: 1` JSONL networks; runs read-only dated expansion, single-hop placement, matched-reassignment null calibration, shared-locus and partner-switch indexing, branch-aware Y/mtDNA search, and SQLite survey tracking | Portable `panel.jsonl`, optional pedigree evidence, and lineage files → deterministic TSV reports and queued nominations |
| [`Genetic Kinship`](genetic_kinship/README.md) | Scores competing three-to-six-person inheritance histories (including 152 unordered trio topologies and custom pedigrees), compares two-to-four-person local chromosome copies, and audits partner-switch windows | Ordered single-allele marker observations (plus optional Discovery panel checks) → joint log-likelihood ratios, leave-one-chromosome-out checks, and review tables |

For [interval-based prediction](INTERVALS.md), Discovery checks identity,
map ownership and the correspondence between measurements and screening
candidates. Adaptive Kinship provides packed panel access and ancestry
controls. Genetic Kinship fits local haplotype mixtures and predicts
withheld observations. Each study owns its sampling rules, pattern graph,
calibration and interpretation.

For the shared historical panel, [Genetic Networks](https://github.com/dgoldman0/genetic-networks/blob/main/GENOTYPES.md)
maintains the merged genotype bundle and its compatibility with specific
registry releases. The toolkit supplies the [packing and merging utilities](tools/README.md)
and checks the panel that the caller supplies. Studies retain their
original inputs and choose the sample for each analysis.

## How the toolkit pairs with specialist tools

The toolkit is designed to sit beside established paleogenomic software as a
fast triage, verification, and portable graph layer.

| Stage in a full study | Specialist tools | Handoff with this toolkit |
|---|---|---|
| Raw read alignment, damage filtering, and genotyping | `bwa`, `samtools`, `pileupCaller`, `AADR`, `Poseidon` | Supply prepared genotype panels, genetic maps, and sample metadata to `Adaptive Kinship` and `Genetic Kinship` |
| Ultra-low-coverage close kinship, contamination, and ROH modeling | `KIN`, `READv2`, `BREADR`, `correctKin`, `TKGWV2` | Provide degree calls and degraded-read checks whose reviewed pairs can be recorded in companion pedigree evidence files |
| Diploid phasing, imputation, and distant IBD (`>= 8 cM`) | `GLIMPSE2`, `ancIBD` | Follow up coverage-eligible candidates surfaced by screening when raw BAMs exist; reviewed intervals enter `schema: 1` network panels |
| Large multi-generation cemetery pedigrees and historical synthesis | Curated study pipelines, `PRIMUS`, `BONSAI`, archaeological and radiocarbon records | Combine small-cluster fits, uniparental branches, chronology, and site context in companion study repositories |

## Operating principles

- **Independent, composable stages:** Genotype screening, curated portable
  graphs, and numerical inheritance fits install and run independently, linked
  through SHA-256 digests and the [`schema: 1` contract](FORMAT.md).
- **Explicit human review between discovery and publication:** Automated
  screens, local copy comparisons, and lineage matches produce read-only review
  reports. Companion studies decide which measured intervals, identity holds,
  and family arms enter a published network release.
- **Transparent evidence layers:** Measured autosomal segments, reviewed
  pedigree records, unreviewed nominations, and Y/mtDNA labels remain distinct
  records so every downstream search preserves exact provenance and supports
  independent replay.
