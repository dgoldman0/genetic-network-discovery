# Search Y and mitochondrial lineages

Start from a historical person or a registered public participant. Discovery
compares their lineage observations directly with other people's observations,
including people in separate groups and people without measured autosomal
segments. A shared branch gives a reason to examine a comparison. People
can carry the same branch for many generations, so its name alone gives
neither a relationship degree nor a date of common ancestry.

The examples use the [synthetic register](examples/lineages/source.txt).
Run them from the repository root or the archive's `source/` directory
with Python 3.10 or later. The installed console command
`genetic-network-lineages` is equivalent to `python3 -m genetic_network.lineages`.
Each command writes tab-separated tables to a new directory. It leaves
the panel, placements, requests, SQLite register and Genetic Kinship
scores unchanged.

## Find people on a branch

```sh
d=examples/lineages
python3 -B -m genetic_network.lineages "$d/east.jsonl" "$d/east-calls.jsonl" \
    --start P --backward --out work/lineage-east
python3 -B -m genetic_network.lineages "$d/west.jsonl" "$d/west-calls.jsonl" \
    --start T --system mt --out work/lineage-west
```

In East, participant P and historical person D have no measured links.
P has Y label `Y1`. D's label `Old` names that same branch in the supplied
tree. The Y group contains A and D. Try `--labels-only` in a fresh output
directory and only A shares the literal label. In West, T shares the
mitochondrial branch `M1` with A, B and C.

By default the search considers both systems in either time direction.
`--system Y` selects the nonrecombining Y chromosome and `--system mt`
selects mitochondrial DNA. `--backward` limits candidates to historical
people with an equal or earlier panel mean year. From a participant it
considers all historical dates. The mean year determines eligibility
for this search. A proposed parental direction needs separate evidence.

For date corrections, use `--backward --backward-by burial --dates FILE`
or choose `birth` to include ages at death. The [calendar reader](PEDIGREES.md#which-years-can-fit-together)
checks the panel digest. A person qualifies if their earliest supported year
is at or before the starting person's latest year. Overlap allows either
order. An unknown historical starting year stops the search. Unknown targets
are omitted, including from a modern start. `people.tsv` retains the original
mean and reports the bounds used for ordering in `order_early` and `order_late`.
With `--backward-by mean` (the default), overrides affect calendar diagnostics
alone. A reviewed range supplies no new estimate of the mean.

Read `groups.tsv` first. Each row lists distinct people whose direct
comparisons agree with the starting evidence at the named resolution.
Someone with several observations can appear at more than one resolution.
`matched_people` counts each person once across all groups, including both
systems. A broad branch can match two of its descendants. A search starting
at either descendant still checks the other directly.

### Read the evidence

* `comparisons.tsv` gives one row per combination of source observations
  for the same system. In a direct search the starting person is **a**.
  The branch columns preserve the text. `same_label` tests literal equality.
  `shared` gives the deepest common node when a tree comparison can resolve
  one, even for two conflicting descendants. For a text match it gives
  the shared label.
* `observations.tsv` identifies each observation once. Join `left` and
  `right` in the comparison to its `key`. The `origins` array retains
  the panel name, release, local person, network, assay and reference for
  every export. `replicates.tsv` compares distinct observations of one
  person. A second export of the same observation adds no replicate.
* `people.tsv` gives the reported date, mean year, review text, recorded
  sex and available birth bounds. `context.tsv` preserves measured
  intervals, reviewed relationships and screened participant entries
  separately. A screened entry identifies a pair and a historical start.
* `summary.tsv` records the release, query, counts and digests. When a
  tree or identity mapping is present, `references.tsv` identifies its
  source and the digest of the supplied definition. Read array and object
  fields as JSON after parsing the tab-separated file with CSV quoting.

| Observation state | Interpretation |
|---|---|
| `same_label`, `different_label` | Text comparison only. The tree is unavailable or the search requested labels only. |
| `same_branch` | Both names resolve to the same node in the reviewed tree. |
| `ancestor`, `descendant` | The branch reported for **a** is respectively broader or more specific than the branch for **b**. A missing downstream call leaves a more specific assignment possible. |
| `conflict` | Both observations have explicit support and resolve to different branches with neither above the other. |
| `incomparable` | The named trees or versions differ. The same spelling can still occur in both. |
| `unresolved` | A branch is missing, flagged, uncertain or absent from a supplied map, or the support is insufficient to call a conflict. |

The `finding` column combines all comparisons for one pair and system.
An entirely compatible set gives `compatible`, or `label_only` if any
match rests on spelling alone. A uniform negative or uncertain state
remains visible. Mixed results, inconsistent or unresolved replicates,
and a Y record for someone recorded as female call for `review`.
When an unflagged blank archive placeholder (`method` `archive`, null
`branch`, `support` `uncertain`, empty `flags`) coexists with a
supplemental call for the same person and system, both records remain
in `observations.tsv` and their pair remains visible in `replicates.tsv`,
while pairwise comparisons evaluate the supplemental call rather than
flagging a replicate disagreement. Any archive flag, uncertain marker
replicate, or conflicting non-null branch still enters `review`.
Only compatible and label-only findings enter the groups. A conflict
in one system leaves the other system available for a separate search.

## Test a family

```sh
d=examples/lineages
python3 -B -m genetic_network.lineages "$d/west.jsonl" "$d/west-calls.jsonl" \
    --trio A B C --evidence "$d/west-family.jsonl" --out work/lineage-family
```

The register identifies B as mother of A and C. All three have mitochondrial
branch M1. Two of the 70 [pedigree templates](PEDIGREES.md#interpretation)
fit the registered parents and birth years. In `branches_1_1` the sons have
different fathers. In `parent_siblings` they have the same father. Both
histories require the maternal transmission. Only the second requires the
same paternal line, which the sons' supported Y1 and Y2 assignments challenge.
The first history remains open. The example assumes those assignments are
reliable and does not estimate a mutation rate or odds for either history.

The three historical people occupy roles A, B and C in command order.
`models.tsv` lists each template's parent-to-child edges, including unsampled
people. The test uses every supplied parent–child relationship among the
three, respecting any known direction. It tests all available birth bounds
together, allowing 12–60 years per generation. The [calendar rules](PEDIGREES.md#which-years-can-fit-together)
apply, including reviewed `--dates` overrides. Missing dates leave the
calendar incomplete unless the known bounds already conflict.

For each template, Discovery assigns every unknown sex in both possible
ways, requiring one mother and one father where both parents appear.
Each person has one assignment throughout a history. A father transmits
the nonrecombining Y to a son. A mother transmits mitochondrial DNA to
all her children. Her son carries that lineage and cannot pass it on
through a paternal step. The calculation follows each copy back to its
earliest represented carrier. Unspecified co-parents are distinct in
these templates. Two separate lines can still carry the same label.

`transmissions.tsv` reports each pair and system. A continuous line is
`required` when every assignment carries it and `possible` when only
some do. It is `excluded` when every assignment breaks the line and
`unresolved` when the sex constraints admit no assignment. The
`evidence` field gives the pair finding, or `missing` if a comparison
lacks observations. Use the same pair and system in `comparisons.tsv`
to locate the observations behind it.

An assignment faces a challenge when it requires a continuous line
with a `conflict` finding. The model counts the assignment once even
if several pairs challenge it. These counts describe alternatives,
without probability weights. The model status gives priority to
`role_conflict` and then `date_conflict`. Among remaining histories,
`challenged` means every assignment faces at least one such conflict.
`open` means at least one assignment survives, including histories with
little evidence. Review mutations, specimen identity and marker quality
before ruling out a history. This test fits no joint genetic score.

## Prepare lineage evidence

Use UTF-8 JSON Lines. The first row has `kind` equal to `lineages`,
integer `schema` equal to 1 and `release` equal to the canonical digest of
the [unchanged panel](FORMAT.md#input-panel). The header binds the entire
file. The order of subsequent rows is immaterial. See the
[East example](examples/lineages/east-calls.jsonl) for complete rows.

Each `observation` row has these fields in addition to `kind`.

| Fields | Contract |
|---|---|
| `person`, `system`, `assay` | Eligible panel ID, `Y` or `mt`, and source assay label. A participant needs no screened entry. |
| `source`, `source_sha256`, `id` | Public reference, lowercase SHA-256 of the original artifact or manifest and a stable observation ID unique within it. Use distinct IDs for different systems, analyses or replicates. |
| `method`, `branch`, `resolution` | `archive` or `markers`, exact reported branch or JSON null, and a description of the available resolution. Convert missing-value codes to null. A marker count supplies no branch. |
| `tree`, `version` | Tree name and version as strings, both null when unknown. |
| `support`, `flags` | Use `reported` for a source label, `supported` for an assignment the study reviewed and supports, and `uncertain` for doubtful or missing calls. Give a list of distinct quality warnings. Any warning keeps the observation unresolved. |
| `markers` (optional) | An object with `source`, `source_sha256`, `build`, `orientation` and four nonempty references within that source. Use `supporting`, `conflicting`, `missing` and `callable` to locate the corresponding site sets. |

The key is the SHA-256 of the UTF-8 canonical JSON array
`[source_sha256,id]`. Repeated exports must agree on the reviewed person
and the observation itself. Assay names and source citations can vary.
The study verifies the actual source bytes, marker orientation and call
quality. Discovery checks digest syntax and internal consistency.
Raw calling, background frequencies and empirical calibration remain
with the study.

A `tree` row requires `system`, `tree`, `version`, `source`, `source_sha256`,
`parents` and `aliases`. Map each canonical branch to its immediate parent,
using null for the single root. Map reviewed aliases directly to canonical
branches. Supply an empty object if none apply. A repeated definition
must agree in full. Cycles, unknown parents and ambiguous aliases fail
validation. Branch spelling and prefixes never determine tree edges.

Include every mandatory identity hold as a `hold` row with `a`, `b` and
`source`, even if an optional pedigree file also carries it. Supply
[birth and arm records](PEDIGREES.md#the-optional-file) with `--evidence`.
Birth records can supply sex. Missing sex leaves the maternal and paternal
roles open even when the direction of a parent–child relationship is known.
`--state` reads supported returns from an existing register. Repeat
`--hide A B` to mask pairs. Reserved people cannot supply observations.
Resolve duplicate master IDs in the register before using either profile,
even if only one has a lineage observation.
A search omits held and hidden comparisons and their context. A trio
requires all three comparisons to be visible. An omitted external file
cannot enforce holds recorded only there.

## Verify a merged release

```sh
d=examples/lineages
python3 -B -m genetic_network.lineages "$d/union.jsonl" "$d/union-calls.jsonl" \
    --source east "$d/east.jsonl" "$d/east-calls.jsonl" \
    --source west "$d/west.jsonl" "$d/west-calls.jsonl" \
    --start A --out work/lineage-union
```

The [mapping file](examples/lineages/union-calls.jsonl) binds both inputs
to the [union](examples/lineages/union.jsonl). Its header names the union
digest. Use one `mapping` row per contributing network with `network`,
`source_release`, `target_release`, `people`, `source` and `source_sha256`.
The reference and digest identify the registry's identity review. Keep
each source observation file bound to its original panel. The command
verifies both releases and rebinds observations and holds in memory.
In this example A's Y observation appears once with two origins. The
eight distinct observations yield a Y group of two and a mitochondrial
group of three when searching from A.

Registry maintainers supply the union's `networks` list on historical
profiles and map source IDs to union IDs in each `people` object. Map
every observed person and both endpoints of every source hold. Within
one source the mapping must be one-to-one. Historical profiles must
retain the panel assay, membership and any source `master_id`. Renaming
requires matching master IDs. Participants keep their IDs and can occur
in only one contributing mapping. Review shared identities before merging.
Conflicting definitions, unmatched people and foreign releases stop the
search. A union file may add holds and trees. All observations enter
through the source mappings. Reissue any optional pedigree and date
files for the union digest.

### Extracting a standalone cohort from a merged release

Registries that already emit `source_networks` on historical profiles and a
standalone `lineages.jsonl` (such as `canonical-registry-v1`) run directly
without `--source` mappings; legacy union-mapping releases trigger union
mode via `networks` on historical `person` records and require every
observed individual in each mapped source panel to remain mapped. In either
case, subsetting a merged release to a partial cohort produces a standalone
panel: preserve original panel provenance in `source_networks` (omitting
`person["networks"]`), retain each `link["network"]` tag so cross-map
guards in `loci` and `pedigrees` stay intact, rebind filtered
`pedigrees.jsonl` records to the new cohort digest, materialize or filter
deduplicated direct `observation`, `tree`, and `hold` records into a
standalone `lineages.jsonl`, and rebind any `projection.jsonl` to the new
release and reconciled `observations_sha256` while dropping empty
projection trees and pruning unused entries from `origins`. The
[`tools.select_cohort`](tools/README.md)
helper automates these steps for both packed genotype bundles and
`schema: 1` graphs.

## Compare names on another reference tree

Use `--projection FILE` when a study has reviewed a set of archive labels
against a particular reference. For example, a father's reported Y label
might name a broad branch while his son's names a narrower branch on the
same line. The comparison can show that the assignments are compatible.
It leaves the father's finer assignment open. A comparison on another
tree is a sensitivity analysis. The study must check source versions,
marker definitions, downstream exclusions and coverage.

A projection is an optional UTF-8 JSON Lines file. Create its header from
the actual panel and the reconciled observations, including all mapped
sources for a union. In Python, after loading `panel`, `calls` and
`sources` as in the [Python interface](#python-interface), use the following
pattern. For a single source set `sources = None`.

```python
from genetic_network.lineages.evidence import Evidence
from genetic_network.lineages.projection import projection_header

evidence = Evidence(panel, calls, sources)
header = projection_header(panel, evidence)
```

The header has `kind` equal to `projection`, integer `schema` 1, the panel
`release` and `observations_sha256` over the canonical JSON object of
reconciled observations indexed by key. Each reference needs two more rows.

* Supply a [tree record](#prepare-lineage-evidence) with an empty `aliases`
  object. Use a distinct name or version for the comparison reference.
* Supply a `project` record with `kind`, `system`, `tree`, `version`,
  `observations` and optional `origins` and audited `crosswalk` fields.
  `observations` maps each exact-name observation key to its exact original
  branch name, which must be a node in the supplied tree. When a study has
  audited non-identical nomenclatures (such as ISOGG alphanumeric paths or
  clade-prefixed Poseidon labels verified via `y_marker` against a target
  YFull tree), add `crosswalk` (a nonempty object mapping each observation
  key to a distinct canonical node in `tree.parents`, strictly disjoint from
  `observations`) together with `crosswalk_source` and a 64-hex
  `crosswalk_sha256` digest identifying the audited crosswalk artifact.
  When `crosswalk` is supplied, `observations` may be empty. A key belongs
  in at most one mapping.

When `origins` is omitted, only unflagged `reported` `archive`
observations from a single original `(tree, version)` are eligible.
To combine reviewed supplemental `markers` calls or multiple source
nomenclatures onto one common comparison tree, include an explicit
`origins` list of distinct `{method, support, tree, version}` objects
(allowing `method` in `archive` or `markers` and `support` in `reported`
or `supported`). Every mapped observation (in `observations` or
`crosswalk`) must be unflagged, carry a non-null non-`uncertain` branch,
and match a declared origin, and every declared origin must be used. A
projection cannot replace a supplied source tree or include `uncertain`
calls. No automatic spelling normalization or prefix rule applies.

Discovery uses the reference when both observations have a mapping to
that same tree. Other comparisons retain the original rules. With
`--labels-only`, Discovery checks the projection and compares literal
original text. The original calls remain untouched in `observations.tsv`
and in the `branch_a`/`branch_b` columns of `comparisons.tsv` and
`matches.tsv` (`same_label` tests literal original equality). The
optional `projection.tsv` identifies mapped observations in the query
(adding `projected_branch` and `mapped_via` columns when a crosswalk is
used), and `references.tsv` gives the tree and crosswalk sources. The
summary records the projection digest. An unresolved difference between
reported branches cannot challenge a pedigree as a supported conflict.

## Sweep all pairs across a panel or union

Use `--sweep` instead of `--start` or `--trio` to enumerate all compatible
pairs across a panel or union in one pass via an inverted branch index,
enforcing the same replicate-review rules, identity holds, `--hide` masks,
union mappings and optional `--projection` trees as direct searches.

```sh
d=examples/lineages
python3 -B -m genetic_network.lineages "$d/union.jsonl" "$d/union-calls.jsonl" \
    --source east "$d/east.jsonl" "$d/east-calls.jsonl" \
    --source west "$d/west.jsonl" "$d/west-calls.jsonl" \
    --sweep --cross-panel --out work/lineage-sweep
```

* `--cross-panel` (multi-panel registries using `source_networks` and
  legacy union panels using `networks`) retains pairs whose panel
  memberships are disjoint.
* `--max-gap YEARS` retains pairs whose calendar birth ranges are both known
  and separated by at most `YEARS` (`0` allows overlapping ranges).
* `--exact-only` restricts matches to exact branch or literal-label matches
  (`same_branch` or `same_label`), omitting nested ancestor–descendant pairs.

The sweep writes `summary.tsv`, `matches.tsv` (one deduplicated row per
matched pair and system with `relation`, `state`, `finding`, `shared`,
contributing `methods`, `gap_years`, network memberships, and existing
measured-link/relationship context), `dual.tsv` (pairs matching in both `Y`
and `mt`), `counts.tsv` (match counts by branch), and `network_counts.tsv`
for multi-panel and union releases.

## Python interface

```python
from pathlib import Path
from genetic_network.lineages import read, report, sweep
from genetic_network.model import Panel

d = Path("examples/lineages")
panel = Panel.read(d / "west.jsonl")
calls = read(d / "west-calls.jsonl")
tables = report(panel, calls, trio=("A", "B", "C"),
                records=read(d / "west-family.jsonl"))
models, fields = tables["models"]
print([r["model"] for r in models if r["status"] == "open"])
```

For direct search pass `start="T"` in place of `trio`. For an all-pairs
panel or union sweep, call `sweep(panel, calls, ...)` with optional
`system`, `labels_only`, `records`, `dates`, `hide`, `state`, `sources`,
`projection`, `max_gap`, `exact_only` and `cross_panel`. Optional arguments
for `report` are `system`, `backward`, `labels_only`, `records`, `dates`,
`hide`, `state` and `sources`. Use parsed rows for records and dates, pairs
for masks, a path for the register and a dictionary mapping each network name
to `(source_panel, source_lineage_rows)` for a union. Each table contains
rows and a column order. A null order uses the first row's keys.
The Python call writes no files. Use `genetic_network.workflow.export`
with the tables and a new directory path to write the same report as
the command line.

For a reviewed reference comparison, pass `projection=read(path)` to `report`
or `sweep`.
