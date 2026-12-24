# Genetic Network Discovery

A modular toolkit for **ancient DNA kinship screening, portable haplotype
networks, and joint multi-person pedigree inference**. It is built for
low-coverage, pseudo-haploid capture and shotgun panels—including cross-study
and historical–modern comparisons—where diploid phasing and imputation are
unavailable or attenuated, and where population structure inflates standard
mismatch-based kinship screens.

Screening, network traversal, and multi-person pedigree modeling are kept
separate by design: genotype screening runs independently of network graphs,
portable JSONL panels carry explicit provenance digests, and read-only network,
locus, lineage, and pedigree checks never mutate reviewed links.

## Where it fits in the ancient-DNA stack

```text
Prepared genotypes (AADR / EIGENSTRAT / 1240k)
  -> Adaptive Kinship          (structure-aware pair screen + 20-seed stability)
  -> Study QC & review         (identity/duplicate holds, transversions, dates)
  -> Genetic Network Discovery (portable panel.jsonl graph, loci, lineages, dated search)
  <-> Genetic Kinship          (joint 3-6 person histories, local copy & breakpoint review)
  -> Optional downstream GLIMPSE2 / ancIBD / raw-BAM validation when reads exist
```

| Standard tool class | Typical role & requirements | How this toolkit complements it |
|---|---|---|
| `READv2`, `KIN`, `TKGWV2`, `PLINK` | Pairwise kinship against a global or local baseline mismatch rate | [`Adaptive Kinship`](https://github.com/dgoldman0/genetic-network-discovery/blob/main/adaptive_kinship/README.md) cross-fits nested population structure across held-out chromosomes, tests `12 cM` window stability across 20 marker selections, and checks matched background peers |
| `GLIMPSE2` + `ancIBD` | Phased diploid IBD segments (typically `>= 0.25x` shotgun or `~600k` 1240k capture) | Screens and prioritizes pseudo-haploid candidates below imputation floors without BAM downloads, feeding reviewed leads to imputation/read checks when BAMs are available |
| `PRIMUS`, `BONSAI` | Multi-person pedigree reconstruction from diploid IBD estimates | [`Genetic Kinship`](https://github.com/dgoldman0/genetic-network-discovery/blob/main/genetic_kinship/README.md) compares competing 3–6-person histories (including 152 unordered trio trees) and local copy/partner-switch hypotheses directly on sparse single-allele markers |
| Per-excavation tables | Isolated site-level kinship lists | [`Genetic Network Discovery`](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md) links reviewed panels across studies into versioned JSONL graphs for dated multi-hop search, single-hop modern–historical placement, locus/junction indexing, and Y/mtDNA branch search |

See [SCOPE.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/SCOPE.md)
for what each package owns, how the toolkit pairs with specialist alignment,
imputation, and pedigree tools, and its operating principles.

## Packages

| Package | What it does | Inputs & runtime |
|---|---|---|
| [Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md) | Follows measured segments, searches dated family paths, indexes shared chromosome loci/junctions, and compares Y/mtDNA lineages | Portable `panel.jsonl` and optional evidence files · Python 3.10+ **standard library only** |
| [Adaptive Kinship](https://github.com/dgoldman0/genetic-network-discovery/blob/main/adaptive_kinship/README.md) | Cross-fits background sharing, tests marker stability, ranks pairs against matched peers and offers an optional first-degree review | Prepared genotype panel, roster, and genetic map · Linux, NumPy, SciPy, `gcc`, `g++` |
| [Genetic Kinship](https://github.com/dgoldman0/genetic-network-discovery/blob/main/genetic_kinship/README.md) | Fits joint 3–6-person pedigree models, compares local chromosome copies, and audits partner switches | Ordered single-allele marker observations (and optional Discovery panel) · Linux, NumPy, `g++` (C++17) |

## Quickstart

**1. Zero-dependency network search (Python 3.10+ stdlib only):**
From a [source checkout](https://github.com/dgoldman0/genetic-network-discovery),
run on the bundled public Erfurt and Tàrrega panel:

```sh
python3 -B -m genetic_network expand applications/jewish/update/outputs/panel.jsonl
python3 -B -m genetic_network.loci applications/jewish/update/outputs/panel.jsonl \
    --junctions 2 --out work/intervals
```

The first command previews dated network expansion without writing state; the
second indexes all 139 measured intervals (`loci.tsv`) and flags partner
changes within 2 cM (`junctions.tsv`). Use a fresh output directory each time.

**2. End-to-end three-package walkthrough (synthetic trio, no downloads):**
On Linux with `gcc` and `g++`, install all three packages in a fresh
environment and run the synthetic workflow from pair screen through network
evidence to joint trio modeling:

```sh
python3 -m pip install . ./adaptive_kinship ./genetic_kinship
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B examples/research_workflow.py work/trio
```

To install Discovery alone without compilers, run `python3 -m pip install .`.
See the [toolkit guide](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md)
for individual installs, CLI commands, SQLite registers, and verification.

## Documentation and companion repositories

| Resource | Covers |
|---|---|
| [SCOPE.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/SCOPE.md) | Package responsibilities, handoffs with specialist aDNA tools, and operating principles |
| [GUIDE.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md) | Installation options, CLI commands, search registers, batch workers, and verification |
| [RESEARCH_WORKFLOW.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/RESEARCH_WORKFLOW.md) | Step-by-step walkthrough across Adaptive Kinship, Discovery, and Genetic Kinship |
| [FORMAT.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/FORMAT.md) | Portable `schema: 1` JSONL panel, evidence, return, and worker schemas |
| [PEDIGREES.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/PEDIGREES.md) | Dated multi-hop searches, group comparisons, and trio feasibility |
| [LOCI.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/LOCI.md) · [BREAKPOINTS.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/BREAKPOINTS.md) | Chromosome-region indexing, local copy comparisons, and partner-switch reviews |
| [LINEAGE_SEARCH.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/LINEAGE_SEARCH.md) | Y-chromosome and mitochondrial branch search, bulk sweeps, and reference-tree projection |
| [tools/experimental/README.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/tools/experimental/README.md) | Standalone experimental conversion, cohort-selection, pre-screening, and serialization helpers (outside packaged wheels) |
| [DESIGN.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/DESIGN.md) · [CLUSTER_INFERENCE.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/CLUSTER_INFERENCE.md) · [LINEAGES.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/LINEAGES.md) · [NOTES.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/NOTES.md) | Architecture notes, unimplemented proposals, archived briefs, and open design items |
| [RELEASE.md](https://github.com/dgoldman0/genetic-network-discovery/blob/main/RELEASE.md) | Packaging, wheels, and combined release layout |
| [genetic-networks](https://github.com/dgoldman0/genetic-networks) | Companion public collection of versioned regional and historical portable panels |
| [adna-cross-site-kinship](https://github.com/dgoldman0/adna-cross-site-kinship) | Companion empirical benchmarks, calibrations, and regional paleogenomic studies |

Licensed under the [MIT License](https://github.com/dgoldman0/genetic-network-discovery/blob/main/LICENSE).
Public datasets retain their original terms and citation requirements.
