# Backward snowballing from a modern pair

A modern pair matches a historical person on one chromosome interval.
An earlier person falls just short of the same screen. Do the two
historical people agree on that interval at positions absent from the
modern arrays?

The experimental `backward-snowball-v1` protocol tests one such step.
`extend` nominates historical pairs from aligned calls, even when no
network link exists. `exchange` tests what the particular intermediate
person contributes across all eligible comparisons. Use [`routes`](../PROFILE_SCAN.md#revisit-the-same-matches-after-a-network-update)
to follow measured links. All three commands leave panels, work requests
and survey registers untouched.

## Prepare the study inputs

Use Python 3.10 or later and NumPy in a source checkout. Follow the
[profile scanner input guide](../PROFILE_SCAN.md) for the packed historical
bundle, modern grids, windows and queries. Use one reviewed historical
record per person. Resolve duplicate records, exclusions and holds in
the input cohort. No graph is required.

In the reference `map.npz`, include `array_sites`, the sorted unique
zero-based marker indexes covered by **any** aligned modern array in
the study, before frequency, region and call filters. For example, if
`a` and `b` index the two aligned arrays on the complete historical map,
write the reference with

```python
np.savez(reference / "map.npz", snp_sha256=digest, q=background_frequency,
         array_sites=np.union1d(a, b))
```

Preparation checks that the union covers every partner grid. Only the
study can verify that it also includes positions removed from those grids.
Retain the original arrays' marker lists and alignment records for review.

Supply the following columns in the bundle's `panel.tsv` or a separate
`--strata` table. The latter must cover exactly the prepared `genetic_id`
values, once each. Rows are matched by identifier. If the prepared roster
includes an assay, the separate table must agree with it.

* `period`, `country`, `assay`, `coverage` and `site` are matching labels.
  Supply a prespecified coverage class and a consistent site name.
  Review missing metadata before selecting the cohort.
* The chronology in the [protocol file](backward-snowball-v1.json)
  determines which additional columns select the earlier person.

| Chronology | Required columns | Condition on the target |
|---|---|---|
| `band` (default) | `period_order`, one distinct integer per period, increasing with time | Lower order than the intermediate |
| `mean` | `mean_ce`, signed year | Earlier mean year |
| `strict` | `early_ce`, `late_ce`, inclusive calendar bounds | Latest year precedes the intermediate's earliest year |

Use negative years for BCE. Ties do not qualify. Two ranges can overlap
under the band or mean rules. These comparisons order historical records
without inferring a line of descent.

## Run the protocol

Set `bundle`, `reference`, `build` and `queries` as in the scanner guide.
Use a fresh output directory for each step. This example uses the
matching columns in the prepared roster.

```sh
protocol=tools/experimental/backward-snowball-v1.json
python3 -B -m tools.profile_scan prepare --bundle "$bundle" --reference "$reference" \
    --build "$build" --out work/prepared
python3 -B -m tools.profile_scan scan --prepared work/prepared --queries "$queries" \
    --protocol "$protocol" --out work/screen
python3 -B -m tools.profile_scan extend --prepared work/prepared --scan work/screen \
    --out work/earlier
python3 -B -m tools.profile_scan exchange --prepared work/prepared --extension work/earlier \
    --test scores --draws 39 --seed 1347 --out work/controls
```

For separate matching metadata, add `--strata FILE` to `extend`.
To measure the effect of all extension filters, repeat `exchange` with
`--test full` and another destination. Both tests use the same assignments
for the same roster, matching groups, draw count, generator and seed.

### Which people enter the comparison?

With `--protocol`, the scanner also writes `targets.tsv`. The combination
of `profile` and `seed` identifies a modern start in `starts.tsv`.
Only diploid partner windows participate. Phased, inferred and direct
copy comparisons retain their usual scan outputs.

Each half needs at least 25 observations, including five transversions,
and a transversion score above 1e-12. A target needs a centered score of
at least `weak_z` (1.5) on **each** half. The `already` flag identifies
targets that reached 2.5 on both halves, before balance, tract and local
replication checks. Only a diploid entry with `kept=1` can serve as the
intermediate. The retained target list uses the global background even
when the intermediate required local replication.

An ordinary scan discards weaker comparisons. To extend it, rerun
`scan` with the protocol and the original queries. Once the lists are
saved, neither later command needs the original queries. Changes to
the study population, frequencies, arrays, coordinates or calls require
a new screen.

### How the historical comparison works

The scanner holds the original window and midpoint fixed. It excludes
the full array union and keeps historical allele frequencies from 0.05
through 0.95. At each jointly called marker, let `a` and `y` be the
intermediate and target dosages divided by two, and `q` the historical
frequency. The centered score sums `(a-q)(y-q)` and divides by the
square root of the sum of `(a-q)² q(1-q)`, with a variance floor of
1e-15. The intermediate defines the variance, so keep the direction
fixed. The descriptive `ratio` is one minus twice the centered numerator
divided by the sum of `2q(1-q)`.

| Default requirement | Protocol fields | Result on failure |
|---|---|---|
| At least 100 joint calls, including 20 transversions | `min_calls`, `min_tv` | `sparse` |
| Score ≥ 3 overall and ≥ 2 on transversions | `min_z`, `min_tv_z` | `scores_failed` |
| Both half scores strictly positive | `min_half_z` | `halves_failed` |
| Positive log likelihood gains overall and on transversions | `min_gain`, `min_tv_gain` | `tract_failed` |

The last step uses the scanner's two-state tract model. At each site
the observed mismatch is `a+y-2ay`, with background `a+q-2aq`. Sharing
reduces the background mismatch to 75%. The model starts in the sharing
state with probability 0.015 and uses entry and exit rates of 0.004 and
0.08 per centimorgan. A passing pair stops here. It cannot start another
round automatically.

## Read the results

Start with `summary.tsv`. It gives cumulative counts through each filter.
For example, two intermediates can produce two new paths to the same
target for one modern start. This counts twice in `new_paths`, once in
`new_targets` and twice in the list of historical pairs to review.

| Extension file | Unit of observation |
|---|---|
| `opportunities.tsv` | Every eligible start, intermediate and earlier target, including failures. Unavailable scores are `NA`. |
| `extensions.tsv` | Passing opportunities, with marker counts, scores, likelihood gains and descriptive peer ranks. |
| `candidates.tsv` | One ordered historical pair per exact physical and genetic interval. `starts` lists the supporting `[profile, seed, already]` triples as JSON. |
| `strata.tsv` | The matching and chronology fields used for every historical person in prepared order. |

The descriptive rank compares the observed intermediate with people of
the same period, country, assay and coverage class who meet the date rule.
It includes the intermediate. `tail` is the fraction of usable peers at
least as strong on both scores, counting ties within 1e-9. It is `NA`
below `min_peers` (five). Selection of passing paths limits this rank to
prioritizing review.

### Reassign intermediates within sites

`exchange` starts from **every** opportunity with `already=0`, including
sparse and failed comparisons. It also matches site, requires at least
`min_peers` members per group, and requires every potential substitute
to meet the date rule for that target. The manifest counts exclusions
under `small_block` and `incompatible`. Substitutes can include the original
intermediate and need no modern match.

The scanner sorts groups by period label, country, assay, coverage and
site. Within each group, it permutes the prepared roster indexes once per
draw and uses that assignment across all intervals. The modern start and
earlier person stay fixed. Draw zero in `exchange.tsv` records the observed
assignment. Each draw has its own assessable denominator. The default
`scores` test stops after the first two requirements above. The `full`
test also applies the half and likelihood filters.

`summary.tsv` reports rates as fractions overall, by modern grid and by
period transition. For each comparison, `ge` counts reassignments at least
as high as the observed rate. The one-sided estimate `p_upper` equals
`(ge + 1) / (draws + 1)`. A zero denominator leaves that rate and the
combined comparison unavailable. Shared population history, family
clusters and linkage between marker sets can influence both tests.
Independent evidence is needed to establish a specific shared segment.

### Reproduce or vary the calculation

Each result directory has a `manifest.json` with file checksums. Protocol
runs also record the configuration, its canonical SHA-256 digest, the
NumPy version and source digests. The prepared reference and upstream
results must match. Edit a copy of the complete protocol file before
scanning to vary the chronology or thresholds. Keep the version identifier
and field names intact. New cutoffs require separate calibration.

The [public replay](../../applications/jewish/README.md#backward-screen-replay)
checks the original diploid method and the within-site score comparison.
It starts from the frozen modern windows and recomputes the historical
results from public calls.
