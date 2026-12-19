# Genetic Network Discovery

Use measured DNA comparisons to decide which pair to check next. A search can broaden a dated network or follow the chromosome intervals associated with one public participant. Both searches can use the same local record of pending work and returned evidence.

The first application starts with published comparisons from [Erfurt and Tàrrega](applications/jewish/README.md). The application includes the compact data needed to run both modes. It works offline with Python 3.10 or later and its standard library. A different public study can supply its own [panel](FORMAT.md) without changing the search code.

The [current public network](applications/jewish/update/README.md) incorporates the completed historical surveys. The main release keeps the 12-centimorgan rule. The separate exploratory comparison tests shorter segments. The [initial panel](applications/jewish/outputs/panel.jsonl) and its original register remain available for replay.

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

**Placement** takes one registered participant and looks up that person's previously screened partners, chromosome windows and historical matches. It carries a common interval through each supported connection. A proposed window must overlap the surviving interval. A measured tract must itself sustain that overlap to extend the path. The first application requires four centimorgans on the same chromosome and overlapping physical coordinates throughout. The queue favors the participant's original starts and longer intersections. Other proposals on the same stretch retain their own provenance. Even an unbroken overlap leaves the identity of the inherited chromosome copy unresolved.

## Continue after review

Save requests in a local SQLite file by supplying `--state`. The following command starts or reopens the public application's register. The same file serves either mode. The first batch on Project Space is already recorded there.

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

The program reads screened candidates and measured segment counts. The originating study runs the raw genome screen, constructs the reserved marker sets, imputes genomes when needed and measures the proposed relationships. No job or message goes to another machine or service from this program.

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

## Recheck everyone against the current network

```bash
python3 -m genetic_network placements "$panel" --state work/practice.sqlite --out work/current
```

This read-only report issues no requests. Omit `--state` to use just the links in the panel. The participant table includes people without an entry. The interval table follows each seed and historical entry once for both partners and retains the surviving coordinates and evidence references at each reachable destination. An extension can reach someone already present among a participant's other starts.

The [automated replay](applications/jewish/automation/README.md) shows how to reproduce both commands with actual public measurements. Sharing the same 60 historical surveys across starts increased the number of participants with a continuous interval from 4 to 32 in this example.

## Verify

```bash
python3 -B verify.py
```

This runs the software controls, the two-step example, the automated replay of 325 historical surveys and the updated network comparison across 1,916 public participants. With a local copy of the source study, `python3 -B verify.py --source ../jewish-genetics` also rebuilds the inputs from the registered Git revisions in a temporary directory. See the [design and acceptance tests](DESIGN.md) and [public application report](applications/jewish/README.md).
