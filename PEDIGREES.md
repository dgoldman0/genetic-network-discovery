# From two comparisons to a family hypothesis

The read-only command `python3 -m genetic_network.pedigrees` works on the existing portable historical panel. It uses supported segments and optionally a second file of reviewed leads, family roles and birth ranges. It never adds a link, issues a request, assigns a family from a ranking or changes the shared register. A contributor can send just the panel for an initial search. Pass an existing register with `--state` to include supported returns.

For a complete [research workflow](RESEARCH_WORKFLOW.md), follow two
reviewed screening results through this search and into a joint DNA
comparison of the same three people.

The [registry reader](IDENTITY.md) supports a stricter policy for studies
that need independent contributors. It removes both people in each identity
hold from all paths before searching. The commands below retain the
pair-level policy.

## Example

With the Pacific panel in the working directory, these searches hide the recorded outer comparison. The first lists possible pairs through the man in the middle. The second ranks every potential intermediary. The third compares family configurations for the three people in that order. Each export requires a new directory.

```sh
python3 -m genetic_network.pedigrees pacific.jsonl --via I24517.AG \
  --hide I24576.AG I24596.AG --out work/forward
python3 -m genetic_network.pedigrees pacific.jsonl --between I24576.AG I24596.AG \
  --hide I24576.AG I24596.AG --out work/reverse
python3 -m genetic_network.pedigrees pacific.jsonl --trio I24576.AG I24517.AG I24596.AG \
  --hide I24576.AG I24596.AG --out work/trio
```

Use `--via '*'` to search all intermediaries. Forward search lists pairs without a registered relationship, lead or measured link. Reverse search keeps people even if a comparison has yet to be made. Both rank by number of arms with measured segments, number with any evidence, then longest common interval meeting the genetic and physical overlap rules. Equal scores receive the same rank. A missing arm requests a check. A lead with no measured interval also needs segment review before it could be used in placement. The two references in `candidates.tsv` identify the longest overlap, if any. Position alone cannot identify a shared chromosome copy. A person under reservation and a trio affected by an identity hold are excluded. Repeat `--hide X Y` to mask additional pairs. Identity holds always remain in force.

## The optional file

Pass `--evidence FILE` with one JSON object per line. Every row has `release` equal to the canonical panel digest printed in the summary and a nonempty `source`. A file belongs to one panel. Recheck the identifiers and reissue the evidence for any different release, including a merged collection.

* A `birth` row contains `kind`, `release`, `source`, `person`, and integer `early` and `late` years. An optional `sex` takes M, F or ?. Supply plausible birth years after accounting for age at death. An archaeological mean date alone sets no direction.
* An `arm` row contains `kind`, `release`, `source`, `a`, `b`, `evidence`, `markers`, `detection`, `copy` and `parent`. Use at most one reconciled row per unordered comparison. Evidence takes `hold` for identity concerns, `lead` for a qualified genome-wide screen, `screen_segment` for additional screening support, `recorded` for a documented relationship, or `parent_child` for that specific relationship. Only the last accepts a person's ID as the parent. Otherwise supply `unknown`. Use a count and a probability from zero to one for markers and detection, or JSON null for unavailable measurements. Copy is a source description or `unknown`. These annotations preserve the evidence for review. Neither a probability nor a reported copy adds a segment or changes a score.

## Interpretation

The `--trio A B C` report uses the two arms alone. Dates, recorded parental directions and compatibility of recorded sexes for joint parents are separate columns. The date test solves all birth inequalities together, using 12–60 years per generation. The templates cover directed chains, ancestors on different sides of B, separate branches from B, full siblings, individual links and unrelated founders. One to three steps per arm and a four-plus-four sensitivity comparison allow unobserved generations. Single-arm alternatives span one to four steps. Some complex pedigrees, including multiple recent paths, are outside this set. Feasibility describes the listed templates only. A degree of zero denotes no genealogical connection in a model. Without parental roles, a link gives a place to test and forces no relationship.

The optional [Genetic Kinship network command](genetic_kinship/README.md#use-a-discovery-panel) uses these same templates to compare inheritance histories on separately supplied marker observations. For a reviewed parent–child path it can also compare the target trio with larger groups of up to six people. The measurement study supplies the observations and calibration. A person may be related to both endpoints through different parents. A path with two strong arms can therefore coexist with unrelated endpoints. The output keeps the competing possibilities visible.

The separate [lineage review](LINEAGE_SEARCH.md#test-a-family) checks each
template against Y and mitochondrial evidence. It considers all three
comparisons and requires them all to be visible. Use the original two-arm
search above for a test that withholds the endpoints.

## Search through several people

Run the following from this checkout. Each command writes a fresh directory.
The first ranks missing pairs through at most two intermediaries. The second
masks the measured mother–son comparison and looks specifically for routes
between them. The register remains read-only. The existing single-intermediary
queries and the mean-date rules of expansion and placement are unchanged.

```sh
panel=applications/jewish/update/outputs/panel.jsonl
python3 -B -m genetic_network.pedigrees "$panel" --chains --out work/chains
python3 -B -m genetic_network.pedigrees "$panel" --chains --max-intermediaries 3 \
  --endpoints I14850.AG I14853.AG --hide I14850.AG I14853.AG --out work/hidden
```

Set `--max-intermediaries` to a positive integer or `all`. Unbounded depth
includes every missing comparison with a route. The search enumerates all
shortest paths per pair, which can be expensive in dense groups. A search
through shared relatives can change direction in calendar time. A proposed
line of descent imposes a different constraint.

Each row in `candidates.tsv` represents one unordered comparison. The original
evidence order uses fewest intermediaries, strongest minimum arm grade and
longest continuous overlap, in that order. The grades are 4 for a measured
recorded relationship, 3 for a measured interval, 2 for a recorded relationship
or supplementary segment screen and 1 for a genome-wide lead. These describe
the available evidence. They give no estimate of relationship degree. Equal
scores share a rank. The dated order breaks remaining ties by decreasing joint
calendar compatibility, followed by unknown dates and then incompatible
windows. Both orders retain every eligible pair. The best path supplies the
evidence for both ranks. An alternative route can break an evidence tie.
`disjoint` records whether two shortest routes have no intermediary in common.
Shared relatives and population history can still correlate the paths.

Inspect `paths.tsv` for every shortest route, its per-arm evidence and longest
arm intervals in centimorgans. A continuous interval must share a chromosome,
physical coordinates and at least the panel minimum genetic length all the way
through. The coordinate map labels (`map_id`, falling back to `network`)
must match. Keep maps consistent within each map group. The references
identify one longest intersection. Zero overlap
leaves the genetic comparison open. Excluded people and identity holds stay
excluded. Hiding a pair removes every arm and measured segment for that pair
before building paths. Observations from outside a release, unresolved
identities and conflicting maps need separate review.

## Compare validation thresholds

Use `--validation` with `--chains` when the panel provider supplies
[pair reviews](PAIR_VALIDATION.md). The file must match the panel,
family records and any register snapshot exactly. A catalog copy that
predates the reviews still supports the ordinary search.

Set `COLLECTION` to a release directory containing both companion files.
The first command keeps every eligible route. The second permits only
steps rated V2 or higher.

```sh
context="$COLLECTION/context/merged"
python3 -m genetic_network.pedigrees "$COLLECTION/merged.jsonl" --chains \
  --evidence "$context/pedigrees.jsonl" --validation "$context/validation.jsonl" \
  --out work/annotated
python3 -m genetic_network.pedigrees "$COLLECTION/merged.jsonl" --chains \
  --evidence "$context/pedigrees.jsonl" --validation "$context/validation.jsonl" \
  --min-validation V2 --out work/robust
```

Read `coverage.tsv` first. Each source counts a pair once, and several
sources can contribute to one pair. Inspect `assessments.tsv` for the
individual checks. Compare the component and candidate counts in
`summary.tsv` across runs with identical depth, endpoints and masks.
Even V0 excludes pairs awaiting review, so a change in connectivity
can reflect which studies have been audited.

In `paths.tsv`, `validation` lists the steps in order. If routes for one
pair tie on length, evidence grade, continuous overlap and calendar
compatibility, `--validation` favors the higher minimum tier. Any tier
outranks `NA`, which means at least one step lacks a tier. Lexical order
of the person IDs resolves any remaining tie.

The `weakest_validation` column in `candidates.tsv` gives the minimum for
the selected path. This tie-break leaves both candidate ranks and the
evidence grade `weakest` unchanged. An earlier unsuccessful test can
appear under `prior_results` when a candidate has no registered arm or
measured link. Hiding that pair suppresses the earlier result too.

## Which years can fit together?

By default the calendar reader accepts integer CE or BCE years and ranges,
including calCE and calBCE, using signed years with BCE negative. It ignores
parenthesized laboratory metadata. Unrecognized dates stay unknown. A mean
outside the reported bounds puts the date on hold. Mean years alone supply
no birth distribution. Without individual ages, the model subtracts a
uniform integer age from 0 to 100 years from a uniform integer burial year.
An explicit birth record in the evidence file supplies a uniform birth range.

To override either source, pass `--dates FILE` with these tab-separated
columns in order. Use one reviewed row per affected person.

```text
release	person	kind	early	late	age_min	age_max	source
```

Use the exact panel digest printed by the command. For `burial`, give the
inclusive calendar interval and age at death in years. For `birth`, set both
ages to zero. For `hold`, use NA for the four numbers. A reviewed override
takes precedence. Record the date source and dating method. The calendar
table gives the resulting bounds, numbers of possible calendar years and
ages and their source. Equal weights within each input interval and
independent uncertainties between people are assumptions. A shared site date
or multiple calibrated peaks can make them poor approximations.

For each untyped arm the close-family hypothesis permits a birth gap up to
60 years times `--steps` in either direction (default 3). This broad test
includes contemporaries. An explicit parent–child relationship requires
12–60 years, respecting a supplied direction. The joint mass sums the
calendar probability of all assignments satisfying every constraint. Each
person receives the same year wherever they occur. The forward and reverse
columns test one directed generation per arm separately. Endpoint mass tests
the two outer people directly under the broad window. No unknown date is
assigned a zero mass.

For a tree, `log_dates` is the natural log of the joint mass divided by the
product of the counts of allowed integer lags, with the logarithm taken
after division. This gives a conditional date likelihood under a uniform net
lag on each edge, using normalized date profiles and conditioning on the
first person's profile. Compare only hypotheses on the same observations
and time scale. This model supplies neither a calibrated distribution of
generation lengths nor a probability of kinship.

The `--trio` command adds a calendar table and a `chronology.tsv` row per
family configuration. It integrates over the sampled people, allowing every
unsampled generation 12–60 years. A lag of 12d through 60d years is feasible
for a directed lineage of d generations. Siblings can share parental birth
years if their births span at most 48 years. Unobserved years need only exist.
The original `models.tsv` and `feasible` summary use the original evidence.
The separate `dated_feasible` count also applies the calendar data. A high
compatibility mass can result from a permissive model.

When selecting people, [the cohort tool](tools/README.md) accepts
`--date-source birth` or `--date-source burial`. For a
[backward lineage search](LINEAGE_SEARCH.md), choose `--backward-by birth`
or `--backward-by burial`. Both use `--dates FILE` for amendments. These
options preserve the difference between a burial interval and birth years
inferred from age at death. The [joint network fit](genetic_kinship/README.md)
can apply the same file to pedigree feasibility. In the pedigree command
itself, the original model table and the dated trio table remain separate.

## Compare two disconnected groups

Supply one person on each side and a complete rectangle of external measurements.
Use a separate mode per assay or marker selection. Values must be comparable
within a mode and increase with the signal. Preserve measured zeros. The first
file below is required. The second enables matched comparisons. Both are
tab-separated and bound to the panel digest on every row.

```text
release	a	b	mode	value
release	person	family	stratum	markers
```

```sh
python3 -B -m genetic_network.pedigrees "$panel" --groups "$a" "$b" \
  --measurements "$scores" --covariates "$people" --out work/groups
```

The two people identify connected groups after any `--hide` options.
For a recovery exercise retain their direct measurement in the separate score
file. The larger group stays fixed, with sorted identifiers breaking ties.
The output compares the maximum to the mean after dropping that pair and the
mean after removing both of those people. Empty residuals remain NA. The
calendar test joins breadth-first trees rooted at the two strongest endpoints
using one proposed untyped link. This examines one possible chronology.
Extra internal edges and alternative genealogies remain untested.

Supply covariates for every nonreserved person. Use conservative family IDs
for exclusion, compatible strata such as islands and positive marker counts.
Each substitute comes from one other connected group outside both reference
families. Match the smaller side in decreasing coverage order by nearest log
marker count, within a factor of 1.25, the same stratum and 200 mean years.
Use each donor once within a subset and each reference family at most once.
Only complete rectangles contribute. The rank fraction includes the target
and counts ties against it. With fewer than 19 substitutes the best possible
fraction exceeds 5%. Without substitutes the rank is unknown. These are
descriptive contrasts. No output writes an edge or issues a measurement.
