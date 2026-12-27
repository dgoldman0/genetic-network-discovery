# Expanding the Erfurt and Tàrrega network

The [updated application](update/README.md) incorporates the completed surveys and carries forward the six outstanding requests. Both nominations in the original single-person example below have now been measured. The original release remains available here for comparison.

The [measurement and calibration study](measurement/README.md) repeats the search with a worker that counts direct marker observations on demand. It also checks how often matched reassignments reproduce the reach of the current network.

## Original application

The [automated replay](automation/README.md) tests how a search grows from one burial and how the measured network changes what a placement search can recover. It uses archived medieval results and keeps the six open comparisons in this application separate.

The first [six requests](outputs/batch.tsv) ask whether an existing medieval match can lead to a person whose DNA can support a further search. All six start at Erfurt. Five point to people buried in present-day Hungary and one to a person buried in Austria. Their dates fall roughly between 550 and 800 CE. A passed comparison could place another measured segment between a modern lead and an older burial.

There is a reason these particular places recur. The earlier screen included many burials from this period in Hungary and Austria. The queue favors comparisons with at least five usable peers and targets with further measured leads. None of the 71 earlier proposals through Tàrrega had five usable peers. In this first batch, the concentration tells us where we can investigate further. Inferring a migration route or ancestry from that concentration would require an independent study of sampling and background sharing.

Two requests account for much of the opportunity. The Kunszállás-Fülöpjakab burial A1814 and the Szarvas burial A1806 have 20 and 19 further destinations respectively. Some destinations recur. If all six requests pass, their [combined follow-ups](outputs/opportunities.tsv) cover 97 candidate windows for 56 burial pairs involving 31 distinct earlier people. All six initial requests await measurement. These counts describe opportunities for expansion across the genome. A placement search needs continuing support for a particular chromosome interval.

## A person can lead to a different first choice

The [placement example](outputs/directed.tsv) starts from public Bray participant B0010. Its first choice is a chromosome 1 comparison between I14736 at Erfurt and I26752 at Osijek. The imported screen has no further nominations from the Osijek burial. This comparison ranks first because the modern pair led to that specific interval. A second lead, on chromosome 13, comes from another pair's nomination on an overlapping stretch. The queue marks that distinction in `own_start`.

Two other Bray participants, B0124 and B0417, [recover the same chromosome 1 overlap](outputs/overlap.tsv) of 8.6496 centimorgans with the archived ROQ7 and I14852 segment. These directions refer to one modern pair. The archived segment checks concern the medieval people. Whether all four people carried one chromosome copy remains open.

## What the tool can use

The [input manifest](outputs/inputs.tsv) pins the public study to Git revision `7b2d8fd`. The [importer](prepare.py) reads only those Git objects. It maps study aliases to the direct assay identifiers, keeps quality flags, dates and mean years, and rechecks both votes for each of 320 archived segments. The two checks agreed on support for 122 segments across 69 medieval pairs. The initial origins are the 26 people in the medieval replay and two further Erfurt people whose nominated comparisons remain pending.

The [standalone panel](outputs/panel.jsonl) contains 1,916 public modern codes, including people with zero qualifying entries. It retains the 1,566 qualifying entry records from the source search. Partner discovery and initial historical screening stay in that study. Here, the same public interval records can lead to new choices as evidence returns.

The [inventory](outputs/inventory.tsv) includes 12 proposals from the two later medieval additions, 287 earlier comparisons through the medieval network and 622 possible follow-up comparisons from an older stratified sample. Of the 259 earlier candidates, 54 already have follow-up nominations in that smaller sample. Missing nominations can reflect the earlier sampling limit. Four [reserved comparisons](outputs/held.tsv), including three of the 287, involve people in an unopened forecast and remain excluded. At the initial origins, 296 requests are eligible.

The [controlled replay](outputs/handoff.tsv) deliberately restricted the search to two previously observed pairs and withheld their evidence. Starting at ROQ4, the first result opened I13862 at Erfurt. A new process could then request I14738 using that person's shotgun assay record. The second return opened that person. This tests the exchange of measurements, persistence and stopping rule. It gives no estimate of the success rate of the six new checks.

## Reproduction

Run the [repository verification](../../README.md) from the tool root. To inspect a rebuilt panel separately, use `python3 -m applications.jewish.prepare ../jewish-genetics --out work/rebuilt`. This command requires the source repository and its registered Git objects. The released panel, searches and replay work independently. Keep measurement files and the active register in the ignored work directory. An updated study release needs a separately identified panel and a fresh verification.

### Backward screen replay

The optional [replay script](backward_replay.py) tests the experimental
[backward snowballing protocol](../../tools/experimental/BACKWARD_SNOWBALL.md)
on 5,120 frozen modern starts and 5,137 eligible historical profiles.
It reads the [public study](https://github.com/dgoldman0/jewish-genetics/tree/7b2d8fdefc895ccc09aac6f6f9a7516c3bbcadfd/modern_placement/04_backward)
from the same pinned revision as the importer. The script checks the
public matrix and marker map against the original input manifest, and
the prepared arrays against the single-person study's file digests.

Set `source` to the study repository and `matrix` to
`medieval_jewish_and_hist_2m.npz`. Provide a `cache` directory with
`v66.p1_2M_compatibility.aadr.patch.PUB.snp`, `AA.npz`, `AB.npz`,
`BB.npz`, `both_arrays.npy` and `map.npz`. The study's
[reproduction guide](https://github.com/dgoldman0/jewish-genetics/blob/7b2d8fdefc895ccc09aac6f6f9a7516c3bbcadfd/modern_placement/04_backward/REPRODUCE.md)
describes preparation of those inputs. Use a fresh output directory
with at least 6 GB of available scratch storage.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B applications/jewish/backward_replay.py \
    --source "$source" --cache "$cache" --matrix "$matrix" --out work/backward
```

The replay checks the weaker target lists and original cutoff flags,
direct entries, counts through each filter, and scores and peer ranks for
all 15,127 passing paths among 159,900 opportunities. Of these paths,
8,790 reach targets below the direct cutoff. The observed assignment
and 39 within-site reassignments must reproduce the archived score
counts overall, across three modern grids and across six period transitions.
The study's additional population and cemetery subsets remain study-specific.
The replay leaves the scan, extension and exchange reports in the output
directory and removes its temporary genotype conversions.
