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

The two checks assess consistency with the reserved observations. Their interpretation depends on the source measurement design. For a study using another measurement model, implement and test its own reader and protocol before issuing work. The current thresholds have no general calibration across populations, genome builds or assay designs.
