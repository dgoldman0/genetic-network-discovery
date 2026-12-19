# Which parts of discovery can run without intervention?

The coordinator selected a batch, started a local measurement program, reviewed the returned observations and selected again. Starting from the person buried at Tàrrega recorded as ROQ4, the search reached 17 people in total. Of the 142 pairs measured, 120 involved a search from someone reached through an earlier result. We deliberately stopped at 12 pairs and reopened the register. The full sequence still agreed with the earlier [replay of completed files](../automation/README.md).

The program had a fixed list of possible comparisons and archived coordinates from imputed genomes. After each selection a separate worker calculated fresh allele mismatch counts from the direct observations on two disjoint sets of markers. It received the complete survey inventory, coordinates and raw marker cache. The archived counts and votes were withheld from that worker. The general tool applied its existing long-segment rules to the returned counts.

## Results of the measurement runs

| Search | Pairs per batch | Batches | Pairs measured | People reached | Modern participants with an extension |
|---|---:|---:|---:|---:|---:|
| Tàrrega before the budget stop | 6 | 2 | 12 | 3 | 4 |
| Tàrrega after resumption, cumulative | 6 | 24 | 142 | 17 | 100 |
| All 26 origins in a separate register | 16 | 21 | 325 | 26 | 122 |

The two registers were isolated. The [worker batches](outputs/batches.tsv) contained 467 pair measurements across the runs, covering 325 distinct pairs. All repeated measurements agreed. Grouping by sample required 668 sample entries across those batches compared with 934 individual pair endpoints. This measures the reduction in repeated preparation requests within each batch. Actual preparation time depends on the worker and its cache.

In the all-origin run, 69 pairs passed, 22 failed, three lacked enough observations and 231 had a completed survey with no eligible segment. All 320 segment coordinates and both sets of counts matched the [withheld survey records](../automation/outputs/observations.jsonl). The [returned files](outputs/measured.jsonl) identify the new source of the counts. The [selections](outputs/sequence.tsv) preserve scope, round, request, path, outcome and file digest. Running the same comparisons from those files in fresh registers reused all 467 measurements without launching another process.

On GEEKOM the [three invocations](outputs/runs.tsv) took [0.275, 3.193 and 3.184 seconds](outputs/elapsed.tsv). The combined process took 6.78 seconds with one low-priority worker and peak memory of about 66 MiB. The public study had already prepared the marker cache, imputed genomes and selected candidate intervals. The measured time covers selection, fresh counts at those coordinates, review and iteration. Extending this to newly sequenced people requires a provider for acquisition, quality control, imputation and interval discovery. The test left the six pending requests in the active application unchanged.

## Testing modern continuity

The [matching groups](outputs/blocks.tsv) follow the public calibration study. Each group contains historical people from the same site, published population stratum and direct assay. The two people added after the initial replay are fixed. Of 1,566 starting entries, 1,497 can move to a peer. For each reassignment the program moves all the entries of a historical person together. It retains the actual chromosome intervals, mean dates and directed links. The two panels received identical assignments.

At the original four-centimorgan minimum, the [main network](outputs/main.tsv) reached 122 modern participants through a measured historical link. Reassignment yielded 110.3 participants on average. Of 9,999 draws, 2,253 reached at least 122. The [exploratory panel](outputs/exploratory.tsv) reached 125 compared with 113.0 on average. The three additional people depend on two paths through the same 6.74-centimorgan stretch. The results show how much continuity the sample and network can produce without preserving the exact assignments. None of these comparisons identifies an individual ancestor or verifies transmission of one chromosome copy.

This repository uses the search engine's route implementation. The public study independently reconstructed the paths from the source tables. All seven overlap levels agree for each panel, including the observed counts, permutation summaries and upper tails. The four-centimorgan comparison was the planned primary test. The other lengths show sensitivity. The tool leaves the decision rules unchanged.

## Reproducing the checks

Run `python3 -B verify.py` from the tool root to compare the saved worker results to the archive, repeat the selection sequences with the cache, and repeat both matched searches. The optional `--source ../jewish-genetics` checks the [input hashes](outputs/inputs.tsv) and the independent calibration at the public study's revision `e5fed6e`. The [plan](PLAN.md) records the design.

For a live replay on a compute host, prepare the public marker cache according to the study in `modern_placement/11_calibration` at that revision. Set `study` to that directory. The Python interpreter needs NumPy for the provider. Use an unused scratch path and destination.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python3 -B -m applications.jewish.measurement.replay \
  --provider "$study/worker.py" --cache "$study/work/worker" \
  --scratch work/fresh-replay --out work/fresh-results
```

The [worker contract](../../../FORMAT.md#local-batch-workers) separates measurements from the search. This particular provider authenticates a public 26-person archive and refuses other releases. The coordinator can run another local program that implements the same contract.
