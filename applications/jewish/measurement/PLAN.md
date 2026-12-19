# Measuring selected pairs in the search loop

The existing automatic search can read completed pair files. This test adds an optional worker that performs the measurement between selection and review. It starts with the same screened candidate inventory. The worker is a command chosen locally by the operator. Panel contents and returned data may never supply a command.

## Boundaries

* Give the worker one batch of distinct missing pairs and a deduplicated sample list. Commit the pending requests first. Run outside the database transaction, require explicit round, pair and wall-time limits and stop after a partial result. Charge a cached observation against the pair budget but skip the computation. A missing survey must never become a negative result.
* Bind each observation to its original release, protocol, people, assays, build and whole-pair identity. Validate the batch and reject unexpected files. Preserve incomplete work after a timeout, invalid response or worker error. Keep already committed rounds. Refuse concurrent workers on the same state or spool and stop on a changed selection. Test multiple windows for one pair, budget exhaustion, retry, partial completion, interruption, invalid evidence, caching and cross-release failures.
* Keep the active application, its historical evidence rules and its six pending jobs unchanged. Perform every measurement in separate scratch registers on the archived public panel. No external dispatch, new imputation or private data.

## Accuracy and operational tests

Use the frozen public 26-person replay and the 325 certified pair inventories. A separate public worker receives the marker observations on two disjoint partitions and the coordinates of archived imputed intervals. It may have the list of covered surveys and empty surveys, never the archived votes as input. Compute the counts only for pairs selected in that round. Recheck paths, per-tract counts and outcomes against the saved results only after the runs. Require every observation and coordinate to agree, including the boundaries of negatives and sparse evidence. Stop on any discrepancy.

Replay the single Tàrrega origin ROQ4 with six slots, first stopping after 12 pairs and reopening, then continue through exhaustion. Test all origins with 16 slots in an isolated second run. Compare the recorded sequences of selected pairs, the historical reach and the participant counts with the prior archive. Include the number of batches launched, unique samples and pairs per batch, computation avoided through reuse, and elapsed time separately. This tests scheduling and computation on available observations. It cannot validate new segment discovery, relationship classifications, or a production imputation provider.
