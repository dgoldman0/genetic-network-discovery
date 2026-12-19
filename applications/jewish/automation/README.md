# What one historical measurement can do for several searches

The clearest gain came from letting participants use one another's results. When every modern search started with an empty historical network, **4 participants** could follow a screened interval across a supported medieval connection. Applying those same 60 distinct historical surveys to everybody raised the count to **32 participants**. The extra 28 required no additional historical measurements.

A historical comparison can reveal segments far from the window that first attracted attention. For example, the strongest screening window for the Tàrrega burial ROQ7 and the Erfurt burial I14852 was on chromosome 10. Their measured segments also included part of chromosome 1. A screened interval for the two public Bray participants B0124 and B0417 overlaps that segment for 8.6496 centimorgans. Starting with either participant alone, the program skipped the chromosome 10 nomination because it could not carry their chromosome 1 interval forward. Once the historical survey was available, the same placement rule recovered the overlap in both directions. [Those directions refer to one modern pair.](outputs/placement.tsv)

## How much of the network could the search rebuild?

We removed all historical links from a replay of 26 people from Tàrrega and Erfurt. We retained one full-depth screening window for each of the 325 possible pairs. The search chose each batch before opening its files, then tested the measured segments using the original two sets of reserved observations. A segment had to pass both checks, including their transversion tests, to open a path.

Starting with just the Tàrrega burial ROQ4, the first six surveys opened one connection to Erfurt. By the end of [round 11](outputs/rounds.tsv), the search had reached all 17 people reachable from that burial in the existing network, including ROQ4. The longest retained path crossed four supported links. Over 24 rounds the program checked 142 pairs. **120 of those checks began from people reached through earlier results.** The extra rounds added evidence among people already reached.

The [complete replay](outputs/results.tsv) began from all 26 people and checked all 325 pairs. Reapplying the checks to 320 eligible segments recovered all 122 supported intervals on 69 pairs with the original coordinates. For 22 other pairs the reserved observations failed a test, three pairs had too little information, and 231 had no eligible tract. The source study had already measured these pairs. This establishes that the program can select, review and reuse their evidence without manual intervention between rounds.

## What the modern starts could use

The public register contains 1,916 participants. Of these, 619 had at least one qualifying historical entry from the prior screen. Each extension below requires overlapping physical coordinates and at least four centimorgans on one chromosome throughout the path. The [coverage table](outputs/coverage.tsv) counts a participant once if any entry extends across at least one historical link. It counts the two directions of a modern pair once for a given seed, historical entry, destination and surviving interval.

| Evidence available to placement | Distinct historical pairs checked | Historical samples involved | Pairs with a supported segment | Participants with an extension | Distinct intervals |
| --- | ---: | ---: | ---: | ---: | ---: |
| Each participant searches separately | 60 | 26 | 10 | 4 | 2 |
| Everyone reuses those same results | 60 | 26 | 10 | 32 | 31 |
| First ten rounds from ROQ4 | 60 | 23 | 15 | 14 | 9 |
| All rounds from ROQ4 | 142 | 23 | 43 | 100 | 90 |
| Complete medieval network | 325 | 26 | 69 | 122 | 110 |

In the separate runs, only 153 participants had an eligible first request. Their 199 requests reduced to 60 distinct pairs. Reusing those results recovered 31 intervals, all involving modern pairs outside the two selected examples. At the [same count of 60 surveys](outputs/equal_pairs.tsv), expansion from ROQ4 found more supported medieval pairs and reached fewer modern participants. A comparison that connects two historical people can be valuable for expanding the network even when none of the screened modern intervals follows that connection.

These are exploratory comparisons on one archive. The 60-pair comparison uses the number selected by the separate runs, and the two schedules touch different numbers of historical samples. Equal survey counts can carry different preparation costs. The data show why it helps to retain the entire measured survey, and why the choice of the next pair depends on whether the goal is historical coverage or placement of modern intervals.

## Why starting from one interval can miss a connection

Of the 110 recoverable intervals, the winning historical screen window fell on a different chromosome in 68 cases and provided insufficient overlap in another 33. Nine windows qualified by position. For seven of those nine, both historical people had the same mean date and the stable identifier order oriented the nomination away from the required direction. This left two directly reachable intervals. The [direction and overlap counts](outputs/first_steps.tsv) separate the effect of that ordering convention from the effect of selecting one window. The replay retained the original ordering throughout.

Every recovered modern extension in this panel went across **one** historical link. The four-link path from ROQ4 concerns network expansion, where the chromosome can change between successive pairs. An overlap can lead to a historical person already present among the original entries. The observations establish compatible coordinates. Whether the people shared the same inherited chromosome copy or a particular ancestor remains unresolved. The replay measures recovery of known results under the existing screen. Predictive accuracy on new people remains open.

## Reproduce the replay

The [plan](PLAN.md) distinguishes the original controls from the follow-up coverage comparisons. The [input manifest](outputs/inputs.tsv) identifies the public study at revision `7b2d8fd` and records each source digest. The importer matches assay identifiers, verifies the complete pair inventory against the segment table before masking, and joins both reserved counts to the exact source row and coordinates. The observations contain raw counts for review. The panel contains nominations and screened entries with every historical link withheld.

From the tool repository root, run the complete checks or create separate files to inspect a single search. Use fresh paths for the example.

```bash
python3 -B verify.py
python3 -m applications.jewish.automation.replay --materialize work/archive
panel=applications/jewish/automation/outputs/panel.jsonl
python3 -m genetic_network expand "$panel" --root ROQ4 --limit 6 --rounds 10 \
    --observations work/archive --state work/experiment.sqlite --out work/first-ten
python3 -m genetic_network placements "$panel" --state work/experiment.sqlite --out work/after-ten
python3 -m genetic_network expand "$panel" --root ROQ4 --limit 6 --rounds 30 \
    --observations work/archive --state work/experiment.sqlite --out work/continue
python3 -m genetic_network placements "$panel" --state work/experiment.sqlite --out work/after-expansion
```

The first readback should find 14 participants with an extension and the second should find 100. The [comparison trace](outputs/comparisons.tsv) and [routes](outputs/routes.tsv) preserve which results made each subsequent origin available. To repeat all analysis tables in a new directory, use `python3 -m applications.jewish.automation.replay --out work/replay`.

The [six outstanding surveys](outputs/pending_pairs.tsv) and [twelve historical samples](outputs/pending_samples.tsv) belong to the separate [active application](../README.md). An isolated copy with an empty observation directory reproduced its original six requests and stopped after one round. The replay supplied no evidence for those comparisons.
