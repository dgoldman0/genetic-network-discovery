# Measurement exchange

## Input panel

Use UTF-8 JSON Lines with a single object per line. The [public release](applications/jewish/outputs/panel.jsonl) is a complete example. The program uses the SHA-256 digest of the canonical rows in file order to bind tasks to one release. It accepts public, non-identifying study codes. Keep raw genomes, private identifiers and local source paths outside the panel.

Every interval is an array of chromosome number, first and last base pair, and start and end in centimorgans. Base pairs are one-based and inclusive. Genetic coordinates accept decimal strings. Each release uses one genome build and a consistent genetic map. Use one reviewed assay record per person and retain the mapping to the source register in the application.

| Record kind | Required fields in addition to `kind` | Meaning |
| --- | --- | --- |
| `panel` | `schema` equal to 1, `name`, `build`, `min_cm` | The first row sets the common coordinate and overlap rules. |
| `person` | `id`, `mean_ce`, `date`, `assay`, `review`, `root`, `reserved` | Mean year orders the search. The date retains the published range. Both flags are booleans. Reserved people cannot enter an active path. |
| `participant` | `id` | A registered modern participant, including a participant without matches. |
| `entry` | `seed`, `a`, `b`, `origin`, `span` | A screened modern pair and its historical match. One seed always denotes the same pair and interval. |
| `link` | `a`, `b`, `span`, `ref` | A previously supported historical segment and its evidence reference. The application verifies these before registration. |
| `proposal` | `origin`, `target`, `span`, `source`, `seeds`, `peers` | A historical pair to check on a nominated interval. Combine repeated starts as a list. Use an empty list for an independent proposal and null for an unavailable peer count. |

A profile can supply historical records alone for expansion. To enable modern placement, add public participant and entry records. The application owns its screening thresholds, source checksums and quality review. Keep completed measurements, unopened forecasts and candidate screens distinct.

[Y and mitochondrial observations](LINEAGE_SEARCH.md#prepare-lineage-evidence)
belong in a separate file bound to this digest. They supply no interval,
proposal or measurement return. A merged panel needs a reviewed identity
mapping for each contributing lineage file.

## Returning an independent measurement

Use one JSON object per completed request, one line per object. The [archived integration fixture](applications/jewish/outputs/replay.jsonl) contains actual counts for a withheld example. The [replay](applications/jewish/replay.py) removes the fixture's `nominated` field and fills `request` from the just-issued task. Each real return supplies the following fields.

| Fields | Content |
| --- | --- |
| `request`, `origin`, `target`, `origin_assay`, `target_assay`, `build`, `protocol` | Copy these fields from the queue in the issued orientation. |
| `source`, `source_sha256` | Public accession or reviewed artifact reference and the lowercase SHA-256 digest of its source artifact or input manifest. |
| `complete` | Set to true upon completion of the requested measurement. Leave unfinished work pending. |
| `tracts` | An array of eligible observed segments. An empty array records a completed search with no eligible tract. |

Each segment requires a unique `segment` string, its actual `span`, and two objects named `check` and `audit`. Each object contains `in_n`, `in_tv`, `in_diff`, `in_diff_tv`, `out_n`, `out_tv`, `out_diff` and `out_diff_tv`. These give total observations, transversion observations, summed mismatch and summed transversion mismatch inside the tract and outside the pair's eligible tracts. The provider must establish sample identity, the common map, the one-copy segment call and the separation of discovery, check and audit positions. The reader checks the supplied labels, digest format, coordinates and count consistency. It cannot establish marker independence or authenticate an external artifact from its reported digest alone.

The first reader implements `reserved-autosomal-ibd1-v1` for autosomal segments with one copy shared identical by descent, at least 12 centimorgans in length. It applies the archived chromosome 6 and 8 exclusions on GRCh37. In each partition require at least 30 inside and 300 outside observations, including six and 60 transversions respectively. Relative to the outside mismatch rates, the inside rates must be below 90 percent for all markers and below 100 percent for transversions. An absent background mismatch rate or too few observations gives a sparse result. A supported segment must pass both tests on the same measured interval. A measured failure takes priority over sparse evidence when no segment passes. Only supported segments can open a new path.

Studies whose calibration supports a different minimum autosomal tract length can opt in on `expand` and `place` with `--min-tract-cm X` (for any positive decimal `X`; `12` remains the default and maps to `reserved-autosomal-ibd1-v1`). Because the `out_*` background counts exclude a pair's eligible tracts, any non-default threshold uses a distinct canonical protocol string `reserved-autosomal-ibd1-min<X>cm-v1` (with normalized decimal digits, e.g. `reserved-autosomal-ibd1-min8cm-v1` or `reserved-autosomal-ibd1-min8.5cm-v1`) with the same chromosome exclusions and marker-count floors. That protocol identifier flows into queued tasks, whole-pair observation `identity` hashes (separating observation filenames in shared directories), and the SQLite register so one register cannot mix minimum tract lengths. Read-only commands (`placements`, `calibrate`, `concordance`, `reconsider`) validate stored records under the register's bound protocol automatically.

The two checks assess consistency with the reserved observations. Their interpretation depends on the source measurement design. For a study using another measurement model, implement and test its own reader and protocol before issuing work. The current thresholds have no general calibration across populations, genome builds or assay designs.

## Whole-pair files

When the provider measures a complete autosomal pair, `--observations` can apply that evidence to all windows for the pair on the same release. Each file is one UTF-8 JSON object. The tool selects the pair before opening the file. A measurement worker can build the object from a row of the exported `pairs.tsv` as follows.

1. Use the `file` value as the destination name inside the observation directory. Copy the string fields `scope`, `release`, `protocol`, `build`, `a`, `a_assay`, `b` and `b_assay` exactly. The scope is `whole_pair`. The two identifiers are in lexical order, independent of search direction.
2. Add `source` with a stable public accession or measurement reference, `complete` with the Boolean value true, and `tracts` with **every** eligible segment from the full survey in the format above. Include segments that failed either test and those with too few observations. The JSON object contains only these eleven fields. The worker keeps the `requests` and `file` columns outside the object.
3. Write the finished file under a temporary name and rename it to the destination after closing it. Leave the destination absent for partial data. Only an explicitly completed survey without eligible tracts can use an empty array.

The file name is the lowercase SHA-256 digest of the eight identity fields encoded with `genetic_network.model.encode`, followed by `.json`. The tool records a separate SHA-256 digest of the actual file bytes and saves the observation in the register. The provider remains responsible for completeness and for the independence of the two marker sets. The [archived example](applications/jewish/automation/outputs/observations.jsonl) has one object per line. The [replay utility](applications/jewish/automation/replay.py) splits these into individual files for the example release.

Automatic selection counts distinct pairs against the round limit. One returned survey can close several outstanding requests and retire unissued windows for the pair. A manual return supplied with `--returns` covers its single request. A subsequent complete survey must include every tract and both sets of counts previously reported for that pair. Completed results are read from the register on later invocations. Replacing a provider file does not revise a stored result. Use a new release and register for revised measurements.

## Local batch workers

A trusted local worker runs only when explicitly supplied with `--worker` as the last command-line option. Its executable and fixed arguments are passed directly to the operating system. The coordinator appends one absolute batch directory argument. It runs one worker process at a time on a POSIX host. Configure the worker's own resource and data access policies separately.

1. Read `pairs.tsv` and `samples.tsv` in the batch directory. These have the same schema as the pending work tables above. They include only missing measurements in the selected batch. Prepare each distinct sample once. Use a separate cache for costly shared inputs and resumable intermediates.
2. Write one complete [whole-pair file](#whole-pair-files) per completed comparison to the supplied `results/` directory. Use the name from the `file` column. Keep any temporary files, logs or checkpoints elsewhere. A complete survey that found no eligible segment returns an empty list of tracts. Missing data, failed quality checks or unfinished work must leave the file absent.
3. Exit successfully after all completed files are closed. The coordinator checks every file against the requested identity, the protocol and any earlier window evidence before publishing it in the observation directory. Partial success records the completed surveys and stops with `waiting`. A nonzero exit, timeout or invalid batch stops the invocation with an error and retains outstanding requests. Diagnostics and staged files remain under `.jobs/` in the observation directory. Only published complete observations can be reused automatically.

The coordinator commits requests before starting the worker and releases the database during measurement. Advisory locks exclude a second coordinator using the same register or observation directory. The selection and register are rechecked before applying evidence. Keep other writers off the same register during a run. A worker must finish its own subprocesses before exiting. On timeout the coordinator terminates the local process group. Detached or remote jobs require their own resource manager.

Use `--peer-threshold N` with `expand` or `place` to set the peer count
that receives priority in the queue. The default is five. At the peer
ranking step, proposals meeting the threshold come first, followed by
unknown counts and then counts below the threshold. All remain eligible.
This setting applies to new selections, including automatic and worker
batches. Pending requests retain their slots. The panel digest, measurement
protocol and evidence thresholds stay the same.

The required limits apply per invocation. `--limit` caps distinct pairs per batch. `--max-pairs` counts selected pairs including cached results. `--rounds` caps batches. `--seconds` sets the common wall deadline for launching and waiting for workers, with review and file handling allowed to finish. A complete cached file skips worker execution. A stopped run resumes with a fresh explicit budget. Inspect `dispatch.tsv` for cache use, batch size, submitted samples, returned files and the corresponding job directory. Each accepted survey can answer several requests for the same pair.

## Matched reassignment

The `calibrate` command reads a tab-separated file with columns `block` and `person`. Assign each eligible historical origin to exactly one block. Include other eligible people as possible destinations for reassigned starts only when the comparison design calls for it. Give a fixed person a unique block. Document the matching criteria before testing. The program sorts blocks and people lexically, shuffles people within each block, and holds the assignment fixed across all minimum overlaps in a draw.

The original participant count includes each person once if any starting interval continues through a supported link. This metric evaluates single-hop placement: a modern interval matches one historical origin directly and extends across a supported link on the overlapping stretch, with no requirement that the modern interval match the destination burial directly. The participant table records the longest such overlap in centimorgans and uses zero for no extension. Each null draw preserves the bundles of starts and recomputes reach on the fixed historical network. The sensitivity table gives the mean, nearest-rank central 95% range and the number of draws at least as large as the observation. The upper-tail estimate adds one to the latter count and the draw count before division. Comparability within groups is a study assumption. Treat repeated looks across thresholds as sensitivity analyses.

### Dual-carrier concordance

To test **dual-carrier same-locus concordance**—where the same modern seed matches both linked historical people independently on an interval overlapping their measured link—use the read-only `concordance` command. Without `--blocks`, `concordance` enumerates observed concordant quartets (`trios.tsv`), binned genomic loci (`loci.tsv`, default `10 cM` bins via `--bin-cm`), and participant summaries (`participants.tsv`). When one `(seed, origin_a, origin_b)` quartet overlaps multiple separate measured links on the same chromosome, `trios.tsv` retains one witness row per link while `summary.tsv`, `loci.tsv`, and `sensitivity.tsv` count the quartet once using its longest overlap.

With `--blocks`, `concordance` reuses the same `block`/`person` file format to evaluate matched-block reassignments across `--minima` (plus optional `--movable-only`, symmetric leave-one-out `--exclude`, and `--any-chrom-control` specificity checks) for quartets, loci, and participants simultaneously. Like `placements` and `calibrate`, interval concordance leaves single-copy versus opposite-copy inheritance to downstream genotype checks.

## External review

The `reconsider` command reads a panel and optionally an existing register. It ignores dates for this undirected comparison, excludes reserved people and uses only supported links. Every pair missing a link with at least one mutual contact is eligible. Order by descending count of contacts sharing an interval, longest overlap in centimorgans, total mutual contacts, then ascending pair of identifiers. Require positive overlap in base pairs on one chromosome and at least the panel minimum in centimorgans. Each witness row shows the longest qualifying intersection and its references, or representative links and empty coordinates when the two links have no qualifying intersection. A shared interval alone cannot establish inheritance of the same copy.

The methods file maps each method name to an object with a string `version` and a nonempty list of distinct `modes`. Person records can include both `source_id` and `source_assay` to specify another representation for comparison. Both default to the panel identity and assay. Review requests bind the panel digest, genome build, sorted endpoints, both representations, method, version and required modes. The limit counts the top ranked pairs, including any with complete evidence. The command writes outstanding requests for those pairs to a table. It launches no jobs.

For each result copy the request fields into one JSON object per line, decoding the `modes` column as a JSON array. Add a source name in `source`, its lowercase file digest in `source_sha256` and an object in `calls`. For instance, two returned modes might have the following calls.

```json
{"all":{"category":"first","raw":"Parent-Child"},"transversions":{"category":"second","raw":"Second Degree"}}
```

Use a separate evidence file per panel. Retain every revision in the file. An identical duplicate is harmless. Conflicting returns for one request fail verification. The reader verifies request bindings and digest format. The data adapter must check the actual source bytes and translate labels. Missing measurements within a completed return use the explicit category `missing`. A missing return generates a request. The history table includes older versions even when a pair has since gained a link. Only the currently specified versions contribute to each suggestion.

The summary categories have the following precedence. An `identity` warning takes priority, then missing evidence, conflict between `unrelated` and any related call, then `ambiguous`. Uniform unrelated calls stand separately. Calls confined to `first` and `second` give `close`. Related calls including `third` give `through_third`. The unanimous degree field records agreement only when all specified calls give the same related degree. Methods and modes can reuse the same observations. A label describes the external calls and never supplies a new interval.
