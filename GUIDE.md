# Toolkit guide

Use measured DNA comparisons to decide which pair to check next. A search can broaden a dated network or follow the chromosome intervals associated with one public participant. Both searches can use the same local record of pending work and returned evidence.

**[Research workflow](RESEARCH_WORKFLOW.md)** follows the same three people
from Adaptive Kinship's pair screen through Genetic Network Discovery's
search for a shared contact to Genetic Kinship's comparison of family
histories. Run the synthetic example to see which files the study supplies,
where evidence needs review and how two strong pairs can have unrelated
people at the ends.

The first application starts with published comparisons from [Erfurt and Tàrrega](applications/jewish/README.md). The application includes the compact data needed to run both modes. It works offline with Python 3.10 or later and its standard library. A different public study can supply its own [panel](FORMAT.md) without changing the search code.

The [updated Erfurt and Tàrrega example](applications/jewish/update/README.md) incorporates the completed historical surveys. The main release keeps the 12-centimorgan rule. The separate exploratory comparison tests shorter segments. The [initial panel](applications/jewish/outputs/panel.jsonl) and its original register remain available for replay.

The [Adaptive Kinship package](adaptive_kinship/README.md) screens pairs
from a prepared genotype panel. It estimates background sharing, tests
whether the same interval survives repeated marker selections and compares
each signal with matched pairs. The study can review these results before
supplying evidence to a network. Screening leaves network records untouched.

The [Genetic Kinship package](genetic_kinship/README.md) compares local
chromosome copies in two to four people and fits pedigree models for
three to six people. Install it separately to test an assumed
parent–child path or use it with Discovery to check a
panel and compare trio histories. Discovery alone needs only the Python
standard library.

## Install the toolkit

The [combined build](RELEASE.md) includes three independent wheels, their
source distributions and the public examples. From a source checkout,
choose an installation in a fresh Python environment.

| Purpose | Command |
|---|---|
| Network search, dated comparisons and lineage review | `python3 -m pip install .` |
| Pairwise screening and marker stability | `python3 -m pip install ./adaptive_kinship` |
| Numerical family models alone | `python3 -m pip install ./genetic_kinship` |
| Discovery and Genetic Kinship with the network adapter | `python3 -m pip install '.[kinship]' ./genetic_kinship` |
| All three packages | `python3 -m pip install . ./adaptive_kinship ./genetic_kinship` |

Both numerical packages use Linux, NumPy and a C++17 compiler named `g++`.
Adaptive Kinship also uses SciPy and `gcc`. The installed
commands are `genetic-network`, `genetic-network-pedigrees`,
`genetic-network-lineages`, `genetic-network-loci`, `genetic-kinship` and `adaptive-kinship`.
Each accepts `--version`. Existing schema 1 panels and
registers keep their original bindings. The [backward search comparison](https://github.com/dgoldman0/adna-cross-site-kinship/tree/4f9a783bc6b0436f9ee9f1be7d7a84d3b447c447/19_backward_snowball)
supports keeping placement priorities unchanged.

## Run a search

From the repository root, preview a six-comparison batch, a search from one historical person and a search from one modern participant.

```bash
panel=applications/jewish/update/outputs/panel.jsonl
python3 -m genetic_network expand "$panel"
python3 -m genetic_network expand "$panel" --root ROQ4
python3 -m genetic_network place "$panel" B0010
```

A preview prints the summary and the proposed checks. Append `--out work/example` to write four tables in a new directory. The summary gives the number of origins and the people reached. The routes table records the evidence along each path. The queue gives the current requests, including assays and coordinates. The reviews table records completed decisions.

**Expansion** searches from the registered origins or a named person. At every step the next person must have the same or an earlier mean date. The search favors new destinations, distributes checks across people, and uses peer coverage and the number of further measured leads to prioritize requests. This favors densely sampled populations. The order reflects opportunities to investigate.

**Placement** takes one registered participant and looks up that person's previously screened partners, chromosome windows and historical matches. It carries a common interval through each supported connection. A proposed window must overlap the surviving interval. A measured tract must itself sustain that overlap to extend the path. The first application requires four centimorgans on the same chromosome and overlapping physical coordinates throughout. Each step is a **single-hop placement**: the modern window matches the starting burial directly and extends across a supported historical link on the overlapping stretch, with no requirement that the modern window match the destination burial directly. The queue favors the participant's original starts and longer intersections. Other proposals on the same stretch retain their own provenance. Even an unbroken overlap leaves the identity of the inherited chromosome copy unresolved.

## Continue after review

Save requests in a local SQLite file by supplying `--state`. The following command starts or reopens the public application's register. The same file serves either mode.

```bash
python3 -m genetic_network expand "$panel" --state work/jewish-10.sqlite
```

Each request identifies the public release, people and proposed interval. A rerun returns outstanding work without issuing duplicate requests. The default six slots include pending comparisons relevant to this search. Set `--limit` to change the batch size. Different searches can have different outstanding requests. Issuing a request writes only to the local register.

The measurement study supplies two disjoint sets of reserved observations for each eligible segment. After obtaining a [return file](FORMAT.md), apply it and select the next batch in one transaction.

```bash
python3 -m genetic_network expand "$panel" --state work/jewish-10.sqlite \
    --returns work/measurements.jsonl --out work/after-review
```

The tool checks the counts, stores the evidence, follows newly supported segments and updates priorities. Conflicting returns abort the transaction. Repeating an identical return is safe. A later invocation can use the same database for placement. A new panel revision needs a new database. Keep the previous database for replay.

The program reads screened candidates and measured segment counts. The originating study runs the raw genome screen, constructs the reserved marker sets, imputes genomes when needed and measures the proposed relationships. The built-in search stays local. An explicitly configured worker provides the measurement step.

## Advance automatically when measurements arrive

The automatic search chooses a complete batch before opening any of its files. It checks available measurements, commits each round and uses the updated network to choose again. A separate measurement program can supply [one complete survey per historical pair](FORMAT.md#whole-pair-files). An empty directory produces the work list. These commands create an isolated register for practice.

```bash
panel=applications/jewish/update/outputs/panel.jsonl
mkdir -p work/observations
python3 -m genetic_network expand "$panel" --state work/practice.sqlite \
    --observations work/observations --limit 6 --rounds 10 --out work/initial
```

The measurement program can use `pairs.tsv` for file names and survey identities and `samples.tsv` to prepare each distinct sample once. Both tables cover all open requests across the register. The current search's unanswered selections appear in `queue.tsv`. The files `attempts.tsv` and `rounds.tsv` record each selection, missing file, review outcome and change in reach for this invocation.

The search stops when its eligible work ends (`exhausted`), a round receives nothing (`waiting`) or it reaches the round limit (`budget`). A missing file occupies a slot until a result arrives. After adding files, rerun the same command with a new output directory. A bad file rolls back its round. Repair the file and resume from the last committed round. The program exits between invocations and never polls in the background.

## Request fresh measurements

The optional [local worker](FORMAT.md#local-batch-workers) receives a batch of distinct missing pairs and a single preparation list for their samples. The tool records the requests, runs the provider, checks the observations, updates the register and selects again. A completed survey can answer multiple windows for the same pair.

For the public [direct measurement example](applications/jewish/measurement/README.md), set `study` to the prepared calibration directory on the compute host. This provider uses the 26-person archived panel and a separate test register. Put the worker command last.

```bash
mkdir -p work/worker-files
OPENBLAS_NUM_THREADS=1 nice -n 15 python3 -B -m genetic_network expand \
  applications/jewish/automation/outputs/panel.jsonl --root ROQ4 \
  --observations work/worker-files --state work/worker.sqlite \
  --limit 6 --rounds 10 --max-pairs 12 --seconds 180 --out work/worker-first \
  --worker python3 -B "$study/worker.py" "$study/work/worker"
```

To resume, keep the same register and observation directory, choose a new output directory and supply the next budget. The limits count batches, selected pairs and time allowed for local execution. The command also supports `place` from a participant. The prepared worker computes marker counts at existing imputed intervals. Other public studies can supply a worker that prepares their own observations.

## Check how often other assignments give comparable reach

```bash
python3 -B -m genetic_network calibrate applications/jewish/update/outputs/panel.jsonl \
  --blocks applications/jewish/measurement/outputs/blocks.tsv \
  --draws 9999 --seed 1348 --minima 4 5 6 7 8 10 12 --out work/overlap-check
```

The [matched comparison](FORMAT.md#matched-reassignment) evaluates this single-hop placement rule: it keeps the observed historical network and varies the assignment of whole sets of starting intervals among comparable people, testing how often matching one burial directly and stepping onto an overlapping historical link yields comparable reach. It returns sensitivity by minimum overlap and each participant's longest continuation. Separate dual-carrier concordance checks—requiring the same modern window to match both linked burials directly on their overlapping stretch—belong to downstream carrier validation. Supply `--state` to include previously received evidence. This read-only operation issues no work and leaves thresholds unchanged.

## Recheck everyone against the current network

```bash
python3 -m genetic_network placements "$panel" --state work/practice.sqlite --out work/current
```

This read-only report issues no requests. Omit `--state` to use just the links in the panel. The participant table includes people without an entry. The interval table follows each seed and historical entry once for both partners and retains the surviving coordinates and evidence references at each reachable destination. An extension can reach someone already present among a participant's other starts.

The [automated replay](applications/jewish/automation/README.md) shows how to reproduce both commands with actual public measurements. Sharing the same 60 historical surveys across starts increased the number of participants with a continuous interval from 4 to 32 in this example.

## Reconsider pairs through shared contacts

```bash
printf '%s\n' '{"example":{"version":"1","modes":["all","transversions"]}}' > work/methods.json
python3 -m genetic_network reconsider "$panel" --methods work/methods.json --out work/review
```

This read-only command looks for historical pairs with a shared contact and no accepted link. It gives priority to contacts where the two intervals overlap. Each person counts once, even with several segments. The output identifies both supporting intervals and lists the external tests missing for the first six pairs. Change the number of pairs with `--limit`. Include previously accepted returns with `--state` and supply archived method calls with `--evidence`. A fresh output directory preserves each comparison. Nothing enters the measurement queue or changes placement. See the [review format](FORMAT.md#external-review).

## Search through relatives and compare groups

The [dated kinship search](PEDIGREES.md#search-through-several-people) ranks
pairs through up to two intermediaries by default. It can also compare two
disconnected groups using external pair measurements. Both keep genetic evidence
separate from calendar compatibility and use the register read-only.

```sh
python3 -B -m genetic_network.pedigrees applications/jewish/update/outputs/panel.jsonl --chains --out work/dated
```

## Start with a chromosome region

The [locus search](LOCI.md) collects overlapping intervals from every
historical pair and shows where three or four people have support on
every comparison. It reports family groups, dates, sources and individual
references. A separate marker comparison tests whether several people
could share one copy. Neither command assigns an ancestral date.

```sh
python3 -B -m genetic_network.loci applications/jewish/update/outputs/panel.jsonl \
    --region 10 79258451 92472343 --out work/chr10
```

### Where do the partners change?

Add `--junctions 2` to the locus search to review staggered matches
that overlap or have up to 2 cM between them. Run without `--region`
to search every chromosome. The [breakpoint review](BREAKPOINTS.md)
shows how to compare alternatives on the original markers and follow
the people who still share a proposed copy. Family controls make a
large difference when many intervals come from the same relatives.

## Test a connection through one person

The [three-person search](PEDIGREES.md) lists pairs connected through a chosen person, searches for intermediaries between two people and tests which family configurations fit recorded roles and uncertain dates. A separate evidence file can preserve genome-wide leads with no measured segment. These searches leave every measured link and pending request unchanged.

## Search Y and mitochondrial lineages

The [lineage search](LINEAGE_SEARCH.md) compares a person's
reported branches directly with others in the panel. It works even when
neither person has a measured segment. In this synthetic example, participant
P shares a Y branch with A and D. The tree records D's older name for the branch.

```sh
d=examples/lineages
python3 -B -m genetic_network.lineages "$d/east.jsonl" "$d/east-calls.jsonl" \
    --start P --backward --out work/paternal
```

The separate evidence file preserves each source and its resolution. A
[trio review](LINEAGE_SEARCH.md#test-a-family) shows which family histories
require transmission along a particular line. Shared labels alone give
no relationship degree or date. The installed `genetic-network-lineages`
command accepts the same arguments.

Discovery also supports an [optional reference tree comparison](LINEAGE_SEARCH.md#compare-names-on-another-reference-tree).
Pass `--projection FILE` to compare reviewed archive labels at different
depths without changing the original observations. Omit the file to
reproduce the original search.

## Fit a family to marker observations

Install both packages from the repository root with
`python3 -m pip install . ./genetic_kinship`. The [network command](genetic_kinship/README.md#use-a-discovery-panel)
takes the original panel, optional evidence and a separate file of ordered
single-allele observations. It reports competing histories and checks
recorded constraints without changing a link. The [standalone example](genetic_kinship/README.md#try-a-family-without-a-network)
uses synthetic calls and needs no panel.

A [synthetic pilot](applications/complex_kinship/README.md) tests an
experimental Python interface for comparing explicit pedigrees. It asks
whether observations from four people can reveal a second line of descent
and distinguish how the two fathers were related. A [paired test with a
fifth relative](applications/complex_kinship/fifth_relative/README.md)
shows how to [report competing histories](genetic_kinship/README.md#read-an-uncertain-comparison)
when a ranking depends on marker choice or a particular chromosome.

## Verify

```bash
python3 -B verify.py
```

This runs the software controls, the two-step example, the automated replay of 325 historical surveys and the updated network comparison across 1,916 public participants, the measurement replay, both reassignment checks and the archived four- and five-person simulations. With a local copy of the source study, `python3 -B verify.py --source ../jewish-genetics` also rebuilds the inputs from the registered Git revisions in a temporary directory. See the [design and acceptance tests](DESIGN.md) and [public application report](applications/jewish/README.md).

## License

Licensed under the [MIT License](LICENSE). Upstream public genomic datasets referenced by the bundled example application remain governed by their original terms and citation requirements.
