# Toolkit guide

This guide walks through installation, every CLI entry point, and the main
workflows across the three packages: **Adaptive Kinship** (pairwise screening),
**Genetic Network Discovery** (portable network search, loci, pedigrees, and
lineages), and **Genetic Kinship** (joint multi-person and local copy models).

For a single worked example following the same three people across all three
packages, start with the [research workflow](RESEARCH_WORKFLOW.md). To load a
larger multi-study collection instead of the bundled Erfurt and Tàrrega panel,
use a release from the [public network collection](https://github.com/dgoldman0/genetic-networks).

## Install the toolkit

The [combined build](RELEASE.md) includes three independent wheels, their
source distributions, and the public examples. From a source checkout, install
only the packages you need in a fresh Python 3.10+ environment:

| Purpose | Command |
|---|---|
| Network search, dated comparisons, loci, and lineage review (stdlib only) | `python3 -m pip install .` |
| Pairwise screening, marker stability, and matched background | `python3 -m pip install ./adaptive_kinship` |
| Numerical multi-person family and local copy models alone | `python3 -m pip install ./genetic_kinship` |
| Discovery and Genetic Kinship with the network adapter | `python3 -m pip install '.[kinship]' ./genetic_kinship` |
| All three packages | `python3 -m pip install . ./adaptive_kinship ./genetic_kinship` |

Discovery alone runs anywhere with the Python 3.10+ standard library. Both
numerical packages require Linux, NumPy, and a C++17 compiler named `g++`;
Adaptive Kinship also requires SciPy and `gcc`. Existing `schema: 1` panels
and registers keep their original bindings.

## Command reference

Each installed console script accepts the same arguments as its `python3 -B -m`
module invocation (`--version` prints the package version). Commands marked
**read-only** never modify panels, issue work requests, or write SQLite state.

| Console command | Module form | Mode | Purpose & detailed docs |
|---|---|---|---|
| `adaptive-kinship` | `python3 -B -m adaptive_kinship` | Read-only on inputs | Structure-aware pair screen, 20-seed stability, matched background and first-degree review ([adaptive_kinship/README.md](adaptive_kinship/README.md)) |
| `genetic-network` | `python3 -B -m genetic_network` | Read-only (preview / `placements` / `calibrate` / `concordance` / `reconsider`); stateful with `--state` | Dated `expand`, modern `place`, single-hop `placements`/`calibrate`, dual-carrier `concordance`, `reconsider`, and batch workers ([FORMAT.md](FORMAT.md)) |
| `genetic-network-pedigrees` | `python3 -B -m genetic_network.pedigrees` | Read-only | Multi-hop intermediary search, group comparison, and dated trio feasibility ([PEDIGREES.md](PEDIGREES.md)) |
| `genetic-network-loci` | `python3 -B -m genetic_network.loci` | Read-only | Chromosome-interval indexing, 3–4-person overlaps, and partner-switch junctions ([LOCI.md](LOCI.md), [BREAKPOINTS.md](BREAKPOINTS.md)) |
| `genetic-network-lineages` | `python3 -B -m genetic_network.lineages` | Read-only | Direct Y/mtDNA branch search, trio checks, and optional reference-tree projection ([LINEAGE_SEARCH.md](LINEAGE_SEARCH.md)) |
| `genetic-kinship` | `python3 -B -m genetic_kinship` | Read-only | Joint 3–6-person pedigree fits, local copy comparisons, and breakpoint reviews ([genetic_kinship/README.md](genetic_kinship/README.md)) |

---

## 1. Screen pairs from prepared genotypes (`adaptive-kinship`)

Start with [Adaptive Kinship](adaptive_kinship/README.md) when you have a
prepared pseudo-haploid genotype panel (`panel.tsv`, packed `panel.npz`, and
GRCh37 `markers.snp`). It cross-fits background sharing across held-out
chromosomes, tests whether candidate `12 cM` windows recur across 20 marker
selections (all markers and transversions), and ranks leads against matched
background peers. Screening leaves network records untouched.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
python3 -B adaptive_kinship/tests/synthetic_panel.py --family work/demo
cd work/demo

adaptive-kinship screen --roster panel.tsv --archive panel.npz --snp markers.snp \
    --out results/screen --moments cache/moments.npz --all-pairs
adaptive-kinship stability --roster panel.tsv --archive panel.npz --snp markers.snp \
    --out results/stability --moments cache/moments.npz --workers 4
adaptive-kinship background --roster panel.tsv --archive panel.npz --snp markers.snp \
    --out results/background --cache cache/background --workers 4
```

When independent evidence supports first-degree kinship, compare a parent
and child (S08 and S10 here) with full siblings (S10 and S11). Run this
optional check from the same demo directory.

```sh
adaptive-kinship first-degree --roster panel.tsv --archive panel.npz --snp markers.snp \
    --pair S08 S10 --pair S10 S11 --moments cache/moments.npz --out results/review
```

In `results/review/summary.tsv`, positive `delta` favors siblings and
negative `delta` favors a parent and child. Compare both marker sets and
the sensitivity ranges. Supply external runs of homozygosity with `--roh`
to check their influence. The local copy probabilities assume full siblings
and cannot establish segment boundaries.

Review identity holds, transversion replication, allele balance, and dates
before exporting accepted pairs into a portable [panel](FORMAT.md#input-panel)
(`panel.jsonl`) and optional family evidence file (`evidence.jsonl`).

---

## 2. Read-only network searches (`genetic_network`)

All examples below work offline with Python 3.10+ stdlib only using the bundled
Erfurt and Tàrrega panel (`applications/jewish/update/outputs/panel.jsonl`).
Supply a fresh `--out` directory each time.

### Preview expansion and modern placement

```sh
panel=applications/jewish/update/outputs/panel.jsonl
python3 -B -m genetic_network expand "$panel"
python3 -B -m genetic_network expand "$panel" --root ROQ4
python3 -B -m genetic_network place "$panel" B0010
```

Without `--state`, these commands preview the summary and proposed checks
read-only. Append `--out work/example` to write four tables (`summary`,
`routes`, `queue`, and `reviews`).

* **Expansion (`expand`)** searches from registered origins or a named burial.
  At every step the next person must have an equal or earlier mean date. The
  queue favors new destinations, spreads checks across people, and prioritizes
  higher peer coverage and additional measured leads—which reflects sampling
  opportunities rather than biological probability.
* **Placement (`place`)** starts from one registered modern participant's
  screened windows and carries the surviving overlap across supported
  historical links (requiring at least 4 cM and overlapping physical
  coordinates in the bundled panel). Each step is a **single-hop placement**:
  the modern window matches the starting burial directly and extends across a
  supported historical link on the overlapping stretch, with no requirement
  that the modern window match the destination burial directly. Even an
  unbroken overlap leaves the identity of the inherited chromosome copy
  unresolved. The [backward search comparison](https://github.com/dgoldman0/adna-cross-site-kinship/tree/4f9a783bc6b0436f9ee9f1be7d7a84d3b447c447/19_backward_snowball)
  supports keeping these placement priorities unchanged.

* **Dual-carrier concordance (`concordance`)** tightens modern placement to a
  closed same-locus triangle: the same modern seed must match *both* linked
  historical people directly on an interval overlapping their measured
  historical link (undirected across contemporaneous dates, reading any
  confirmed links in `--state` read-only). Supply `--blocks` (`block` and
  `person` TSV) to calibrate observed quartets, binned loci, and participants
  against matched-block reassignments, with optional `--movable-only`,
  `--exclude` leave-one-out holdouts, and `--any-chrom-control`.

```sh
python3 -B -m genetic_network concordance "$panel" --out work/concordance
```

### Search through relatives, intermediaries, and groups (`pedigrees`)

The [dated kinship search](PEDIGREES.md) inspects pairs connected through one
or two intermediaries by default, evaluates which family configurations fit
recorded roles and uncertain calendar ranges, and compares disconnected groups
using external pair measurements. Separate evidence files can preserve
genome-wide leads that lack a localized `12 cM` segment. Both genetic evidence
and calendar compatibility are reported separately, and the register is read
only.

```sh
python3 -B -m genetic_network.pedigrees applications/jewish/update/outputs/panel.jsonl \
    --chains --out work/dated
```

See [PEDIGREES.md](PEDIGREES.md#search-through-several-people) for multi-hop
path options, single-intermediary searches (`--between`), and group
comparisons.

### Index chromosome regions and partner changes (`loci`)

The [locus search](LOCI.md) collects overlapping intervals across all
historical pairs and identifies loci where three or four people share support
on every comparison, reporting family groups, dates, sources, and references.

```sh
python3 -B -m genetic_network.loci applications/jewish/update/outputs/panel.jsonl \
    --region 10 79258451 92472343 --out work/chr10
```

Add `--junctions 2` (and omit `--region` to scan all chromosomes) to flag
staggered matches that overlap or sit within 2 cM of a partner change
(`junctions.tsv`). The [breakpoint review](BREAKPOINTS.md) uses the original
markers to compare short gaps, overlapping matches, and distinct parental
copies without assigning an ancestral date or modifying the network. Family
controls matter heavily when multiple intervals come from close relatives.

### Search Y and mitochondrial lineages (`lineages`)

The [lineage search](LINEAGE_SEARCH.md) compares reported paternal and maternal
branches directly, even when neither person has an autosomal segment. The
companion lineage file preserves each call's source and resolution, and a
[trio review](LINEAGE_SEARCH.md#test-a-family) checks which family histories
require transmission along a given uniparental line. Shared labels alone do not
establish relationship degree or age.

```sh
d=examples/lineages
python3 -B -m genetic_network.lineages "$d/east.jsonl" "$d/east-calls.jsonl" \
    --start P --backward --out work/paternal
```

Pass `--projection FILE` to run an [optional reference-tree comparison](LINEAGE_SEARCH.md#compare-names-on-another-reference-tree)
matching reviewed archive labels at different tree depths without altering the
underlying calls. When [extracting a partial cohort from a merged release](LINEAGE_SEARCH.md#extracting-a-standalone-cohort-from-a-merged-release),
omit `person["networks"]` (keeping panel provenance in `source_networks` and
preserving `link["network"]` cross-map tags), materialize standalone
`lineages.jsonl` observations, and prune unused projection `origins` so every
read-only Discovery command runs directly on the cohort without `--source`
mappings (automated by [`tools/experimental/select_cohort.py`](tools/experimental/README.md)).

### Read-only network audits (`placements`, `calibrate`, `reconsider`)

* **Recheck all participants (`placements`):** Follows every participant's
  starts once across the current network (add `--state` to include accepted
  returns) and records surviving coordinates and references at each reachable
  destination without issuing requests:

  ```sh
  python3 -B -m genetic_network placements "$panel" --out work/current
  ```

* **Matched reassignment calibration (`calibrate`):** Keeps the observed
  historical network fixed and permutes whole sets of starting intervals among
  comparable people to measure how often the single-hop placement rule produces
  comparable reach by chance across overlap thresholds (separate dual-carrier
  checks belong to downstream carrier validation):

  ```sh
  python3 -B -m genetic_network calibrate applications/jewish/update/outputs/panel.jsonl \
      --blocks applications/jewish/measurement/outputs/blocks.tsv \
      --draws 9999 --seed 1348 --minima 4 5 6 7 8 10 12 --out work/overlap-check
  ```

* **Reconsider unlinked pairs through shared contacts (`reconsider`):** Lists
  historical pairs that share an intermediary (prioritizing overlapping
  intervals) and reports which external method checks are missing from an
  external [review catalog](FORMAT.md#external-review):

  ```sh
  printf '%s\n' '{"example":{"version":"1","modes":["all","transversions"]}}' > work/methods.json
  python3 -B -m genetic_network reconsider "$panel" --methods work/methods.json --out work/review
  ```

### Combining placement with direct diploid review

Single-hop `place` and `placements` trace overlaps across links above the
panel's length floor, keeping cross-era search selective while omitting
shorter direct tracts below that floor. When diploid calls are available,
direct modern-to-ancient diploid conflict checks separate shared single-copy
haplotypes from endogamous-population array false positives. Requiring direct
support at both ends of a historical link (dual-carrier concordance) further
separates single-copy sharing from opposite-homolog bridges.

---

## 3. Fit joint families and local copies (`genetic-kinship`)

Install Discovery and Genetic Kinship (`python3 -m pip install . ./genetic_kinship`)
to compare competing 3–6-person inheritance histories or local chromosome-copy
assignments directly on ordered single-allele observations.

* **From a Discovery panel:** The [network command](genetic_kinship/README.md#use-a-discovery-panel)
  reads the panel, optional `evidence.jsonl`, and ordered marker calls,
  comparing competing histories and recorded constraints without modifying any
  link.
* **Standalone without a network:** The [standalone example](genetic_kinship/README.md#try-a-family-without-a-network)
  fits assumed paths directly on synthetic calls.
* **Complex multi-relative comparisons:** A [synthetic four-person pilot](applications/complex_kinship/README.md)
  and a [paired five-relative test](applications/complex_kinship/fifth_relative/README.md)
  illustrate how to [report competing histories](genetic_kinship/README.md#read-an-uncertain-comparison)
  when rankings shift across marker selections or chromosome omissions.
* **Experimental local phase review (Python API only):** The pure-NumPy
  `genetic_kinship.phase_review` subpackage ([local phase review](genetic_kinship/README.md#local-phase-review-experimental),
  [v0 specification](genetic_kinship/PHASE_REVIEW_PLAN.md)) compares
  genuine sharing boundaries against phase switches on a supplied window
  without a C++ compiler or Discovery. Modern high-coverage phased
  carriers typically span `5–10 cM` with at most one switch, fitting the
  single-switch `sumprod` model directly; ancient GLIMPSE2-imputed
  genomes often carry multiple natural switch errors per `10 cM`, so
  single-switch `sumprod` can absorb extra switches into a false
  boundary. When modern phased carriers exist for a historical locus,
  place a modern partner-blinded phased carrier in `P0` (`PDS`, `PPS`,
  or `PDDS`, masking originally missing array sites) and pass ancient
  genomes strictly as raw single-allele observations (`SingleAllele`,
  `S`) so GLIMPSE2 switch errors and imputation never enter the fit.
  Reserve GLIMPSE2-imputed ancient `P0` layouts for ancient-only loci or
  four-way ancient-anchored checks; when `multi_switch_mimic` fires,
  inspect unconstrained `fhmm` per-bin tracks alongside narrower windows
  (such as `2–6 cM`), expect held-out heterozygous orientation selection
  to abstain across unlocalized ancient switch zones, and decompose
  four-way `background_subgroup` rejections into three-person sub-trios
  to separate opposite-homolog bridges from pairwise sharing failures.

---

## 4. Stateful registers, return files, and batch workers

For iterative studies where new pairwise measurements arrive in rounds,
`genetic_network` tracks pending requests and accepted returns in a local
SQLite register (`--state`). The bundled [Erfurt and Tàrrega application](applications/jewish/README.md)
and its [updated survey release](applications/jewish/update/README.md) preserve
the main `12 cM` panel, an exploratory shorter-segment panel, and the archived
initial panel for replay.

### Save requests and ingest reviewed returns

```sh
panel=applications/jewish/update/outputs/panel.jsonl
python3 -B -m genetic_network expand "$panel" --state work/jewish-10.sqlite
python3 -B -m genetic_network expand "$panel" --state work/jewish-10.sqlite \
    --returns work/measurements.jsonl --out work/after-review
```

Each request records the panel digest, pair, and proposed interval; rerunning
returns open work without duplicating requests. The originating study computes
the underlying raw-genome or imputed measurements on two disjoint reserved
marker sets and supplies a [return file](FORMAT.md#returning-an-independent-measurement). Conflicting
returns abort the transaction; identical returns are idempotent. A new panel
revision requires a new database (keep the previous register for replay).

### Advance automatically from an observation directory

When a separate measurement pipeline writes [one complete survey per historical pair](FORMAT.md#whole-pair-files),
`--observations` ingests available files round by round, updating priorities
after each committed round and exiting on `exhausted`, `waiting`, or
`budget` (it never polls in the background):

```sh
mkdir -p work/observations
python3 -B -m genetic_network expand "$panel" --state work/practice.sqlite \
    --observations work/observations --limit 6 --rounds 10 --out work/initial
```

External pipelines can read `pairs.tsv` (survey IDs and file names) and
`samples.tsv` (unique samples to prepare once), while `queue.tsv`,
`attempts.tsv`, and `rounds.tsv` record unanswered selections and round-by-round
reach changes. A malformed file rolls back only its round.

### Run an explicit local batch worker

An optional [local batch worker](FORMAT.md#local-batch-workers) receives each
batch of missing pairs and a deduplicated sample list, executes under explicit
pair and wall-clock budgets, and returns checked observations. For the public
[direct measurement example](applications/jewish/measurement/README.md) (using
the 26-person archived panel and a prepared `$study` directory), put `--worker`
last:

```sh
mkdir -p work/worker-files
OPENBLAS_NUM_THREADS=1 nice -n 15 python3 -B -m genetic_network expand \
    applications/jewish/automation/outputs/panel.jsonl --root ROQ4 \
    --observations work/worker-files --state work/worker.sqlite \
    --limit 6 --rounds 10 --max-pairs 12 --seconds 180 --out work/worker-first \
    --worker python3 -B "$study/worker.py" "$study/work/worker"
```

The [automated replay](applications/jewish/automation/README.md) reproduces
both `placements` and `calibrate` on 60 historical surveys, increasing
participants with a continuous interval from 4 to 32.

---

## Verify

```sh
python3 -B verify.py
```

This runs the full unit test suite (including guide link and anchor checks),
the two-step example, the automated replay of 325 historical surveys, the
updated network comparison across 1,916 public participants, the measurement
replay, both matched reassignment checks, and the archived four- and
five-person simulations. With a local copy of the source study,
`python3 -B verify.py --source ../jewish-genetics` also rebuilds the inputs
from pinned Git revisions in a temporary directory. See the
[design and acceptance tests](DESIGN.md) and
[public application report](applications/jewish/README.md).

## License

Licensed under the [MIT License](LICENSE). Upstream public genomic datasets
referenced by the bundled example application remain governed by their original
terms and citation requirements.
