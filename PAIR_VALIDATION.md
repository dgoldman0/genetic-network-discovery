# Validation for pedigree paths

How much of a family network remains connected if every comparison along
a path must meet the same standard of validation? Consider two documented
relatives. A later study measures a segment they share. Under the
[current scoring rules](genetic_network/pedigrees/chains.py), the
documentation alone earns grade 2, the measurement alone earns grade 3
and the two together earn grade 4. Both studies could have used the same
sequencing reads.

The [chain search](PEDIGREES.md#compare-validation-thresholds) keeps the
evidence grade and reports the checks each pair has passed on a separate
scale. A validation threshold changes which pairs a route can cross.
The analysis leaves the source records, register and measurements intact.

## Preserve the observations at merge time

An *arm* records what is known about one step between two people. The
[portable catalog](https://github.com/dgoldman0/genetic-networks/blob/391045d15fde9d0aa19ca13ab1e7f0703609cfbc/catalog.py)
previously allowed a later `screen_segment` to replace a `recorded` arm.
When another source supplied the same label and parent, the first arm
won. Both rules could hide evidence. Releases using `pair-support-v1`
keep the contributing records available through the validation file.
Older releases retain their original merge rules for reproducibility.

Keep the existing identity, source ownership, assay and map checks.
Group the eligible observations by unordered pair before choosing the
single arm that [existing readers](genetic_network/pedigrees/search.py)
accept. Use the first applicable rule below, regardless of file order.

| Observations for the pair | Arm to publish |
| --- | --- |
| Active identity hold | Keep `hold` in the pedigree and lineage records. Block publication if an active measured link crosses it. |
| Reviewed `parent_child` with compatible evidence | Keep the relationship and any reviewed parent ID. Preserve an unknown direction when the evidence leaves it open. |
| Documented relationship | Keep `recorded`. Retain any screening result with its own source. |
| Segment screen, with or without a lead | Use `screen_segment`. |
| Lead alone | Keep `lead`. |
| Measured segments without an arm | Keep the links alone. |

Contradictory parent IDs, incompatible relationship claims and attempted
withdrawals require an explicit source review before publication. Never
infer direction from sorted identifiers or wording in a source note.
For equivalent arms prefer the designated source owner, breaking ties
by source ID in lexical order. Carry that row's marker count, detection
probability, copy description and source together. Keep each contributing
row available by reference, including repeated labels and the other
sources of a deduplicated segment.

An arm supplies no coordinates. Only accepted `link` records supply
measured intervals. An active hold remains binding through filtering,
masking and later reanalysis. A failed robustness check has a different
meaning and must never create an identity hold.

## What the validation tier measures

The `pair-support-v1` policy assesses the case for using a pair
in a search for relatives. A study must specify the test,
background population, controls and acceptance rule for that claim.
The study evaluates its measurements. Discovery derives the tier from
the reviewed results. The tiers are cumulative so that each higher
threshold selects a subset of the preceding one.

| Tier | Additional requirement |
| --- | --- |
| V0 · Candidate | A reviewer has identified the pair, its source and a reason to retain it for investigation. |
| V1 · Reproducible screen | A replay with identified inputs, protocol, software version and acceptance rule reproduces a positive result within the stated tolerance. |
| V2 · Robust screen | The result survives at least two distinct kinds of prespecified sensitivity test and all required robustness checks. |
| V3 · Corroborated | A separate analysis of raw reads or diploid genotypes supports the same claim and passes its identity, quality and background controls. It may reuse the original libraries. |
| V4 · Independently replicated | A second investigation confirms the claim under a prespecified rule using independently generated observations for both people. Reviewers document that neither person's libraries or reads overlap the evidence credited at earlier tiers. |

For V2, the eligible tests vary marker selection, omit chromosomes
or change the comparison population. Several regional backgrounds count
once. Repeated draws or changes of random seed add no new kind of test.
A check used to define the primary call cannot also count as a sensitivity test.
Changing software, remapping reads or imputing the same samples again
cannot establish V4.

No probability of kinship or error rate follows from a tier.
Keep the individual results visible even when a prerequisite is missing.
For example, a successful diploid check
without the required sensitivity tests remains visible at V1 if the
screen was reproduced.

Keep the scope of each check explicit. Evidence that two people are
related can leave their degree and parental direction open. A pair can
also have several segments, only one of which a study examined directly.
Record tests of a particular relationship, direction or interval against
that claim. They contribute to pair support only through a reviewed
decision about the pair. A tier never assigns parentage, certifies all
the pair's intervals or establishes inheritance along a path.

### Missing and contradictory evidence

Use `unassessed` for any comparison awaiting its first review. V0 requires an
affirmative nomination. Preserve a completed negative result, inadequate
coverage and a pending check as distinct outcomes. An optional missing
check earns no credit. A required check with insufficient data leaves the
affected tier out of reach.

A failed required test or a contradictory result about the same claim
puts the pair in `review` until adjudicated. A reviewer can reject the
claim, retain the pair with a documented reason or request more evidence.
Only a retained pair receives a tier. Assign the highest tier for which
all prerequisites pass. A reviewer cannot waive a failed test to reach
a higher tier. A later decision can lower a tier and must cite the
previous decision and explain what changed. A disagreement confined to
parental direction goes to the relationship review. It need not invalidate
evidence of relatedness.

## A portable record of the checks

Supply a UTF-8 JSON Lines file such as `context/merged/validation.jsonl`.
The [panel format](FORMAT.md#input-panel) and [pedigree row
fields](PEDIGREES.md#the-optional-file) stay unchanged. Each object
requires exactly the fields listed below. The [synthetic tests](tests/test_pair_validation.py)
construct complete examples for every tier and for a local register.

| Row or nested object | Fields |
| --- | --- |
| First row | `kind` set to `validation`, integer `schema` equal to 1, `policy` set to `pair-support-v1`, `release`, `evidence_sha256`, `state_sha256`, `artifacts` |
| Comparison | `kind` set to `pair`, `a`, `b`, `arm`, `links`, `sources`, `status`, `checks`, `review` |
| Each element of `checks` | `id`, `scope`, `test`, `protocol`, `version`, `source`, `detail`, `outcome`, `depends`, `libraries`. Interval checks also require `link`, `map_id` and `span`. |
| Non-null `review` | `source`, `reason`, `primary`, `used`, `required`, `independent`, `supersedes` |
| Optional earlier test of an absent pair | `kind` set to `prior`, `a`, `b`, `test`, `outcome`, `source` |

Set `release` to the panel digest. The `artifacts` object maps each public
artifact ID to its `revision` and lowercase `sha256`. Each source reference
is an array of two nonempty strings, the artifact ID and a row key.
Write the two person IDs in lexical order. For a pair, copy the arm's
`source` string into `arm` or use null when absent. Put the sorted list
of measured link references in `links` and all contributing source
references in `sources`. Keep the references to equivalent observations
even when they contribute just one segment. A prior result records the
study's test and disposition without adding an arm or link.

Set `status` to `held` or `unassessed` with null `review`, or to `review`,
`rejected` or `retained` with a review object. Each check names the
protocol and version, describes the claim in `detail` and lists check IDs
in `depends`. Use `pass`, `fail`, `pending`, `sparse`, `no_hit` or
`inconclusive` as its outcome. Only `pair` checks can earn credit.
The scopes `relationship`, `direction` and `interval` preserve narrower
findings. An interval must match the named measured link, map and span.

A review supplies its source and reason. Use a preceding decision's
reference in `supersedes`, otherwise null. Set `primary` to the ID of the
`screen` check, or null for a nomination without a selected screen.
List additional check IDs in `used` and the mandatory sensitivity tests
among them in `required`. Each admitted check depends on the primary screen, which
has no dependencies. Further dependencies must also be admitted.
The tests `replay`, `markers`, `chromosomes`, `background`, `raw`,
`diploid` and `replication` implement the criteria above. A check earns
credit only if it and all its dependencies pass.

Set `independent` to null unless a reviewer has confirmed an independent
acquisition. In that case supply the ID of the replication check and
provide `libraries` on every admitted check as two lists of original
library IDs in endpoint order. Use null for unknown libraries in other
reviews. A library shared with an earlier check rules out independence.

Use the panel's canonical digest and the chain report's `evidence_sha256`
over the ordered, decoded pedigree records. The latter matters because
correcting an arm can leave the measured panel byte-for-byte unchanged.
For `--state`, bind the companion to a single read-only snapshot by hashing
the list of completed `[request_id, verified_return]` pairs sorted by
request ID. Use null for a run without a register. Build the graph from
that same snapshot. Use SHA-256 over UTF-8
[`encode`](genetic_network/model.py) output for these lists.

The publisher verifies each input artifact against its digest and records
its public accession or pinned revision, SHA-256 and row key. Track the
underlying sample and library identifiers across renamed files and derived
calls. Unknown overlap cannot satisfy independence. Keep earlier decisions
and negative checks in the source history. Each current review must account
for relevant contrary findings. Repeating a check through another panel
adds provenance and earns no further credit.

Before applying any user masks, match the pair rows exactly to the union
of eligible arm and measured pairs, including held arms. Emit explicit
`unassessed` rows for gaps. Require `held` to agree with the pedigree holds.
Check prior results separately against registered, nonreserved people.
Reject duplicate or missing pair rows, unknown references, conflicting
check IDs, cyclic dependencies, mismatched inputs and unsupported policies.
Sort pairs and check IDs for reproducible exports. Discovery recomputes
each tier from one review of the same claim. The publisher remains
responsible for verifying the observations and their independence.

## How the search works

Use these options only with `genetic_network.pedigrees --chains`.
Without them the earlier exports and ranking remain unchanged.
`--validation FILE` annotates paths and breaks ties between routes for
the same pair. With that file, `--min-validation V0` through `V4` restricts
traversal. Even V0 excludes `unassessed`, `review` and `rejected`. Omit
the threshold to see those comparisons in context.

1. Apply reservations and holds as today. A hold also forbids both people
   appearing anywhere together on a route. An explicit `--hide A B`
   removes every observation of that comparison, including its assessment
   and any prior results, from the search. It cannot lift a hold.
2. Save the set of observed pairs after hiding and before thresholding.
   These pairs remain ineligible as missing endpoints, including for an
   explicit `--endpoints` query. Only deliberate hiding opens an observed
   comparison for a recovery test. A prior negative test with no arm or
   link leaves the pair open. Show its outcome and reference on the
   candidate so a researcher can decide whether a repeat is justified.
3. Build adjacency from the pairs meeting the threshold. Apply the same
   decision to the arm and every measured link for that pair, including
   returns from the register. No validation row creates an edge. Run
   breadth-first search on this graph. Keep the existing depth limit,
   equal-length alternatives and hold checks during path reconstruction.
4. Rank surviving routes by the existing rules for length, weakest
   evidence grade, continuous overlap and dates. Preserve the map and
   physical overlap checks. The threshold selects pairs. The reported
   overlap still describes their measured intervals, with no additional
   claim about validation of the shared stretch.

For example, suppose A–B–D has tiers V3 and V1, while A–C–E–D has V2
on every step. With two intermediaries allowed, an unrestricted search
returns A–B–D. At V2 the longer path becomes the shortest eligible route.
Filtering the original report would lose it. If A–D already has a V1 lead,
neither search should nominate A–D unless the analyst hides that lead.

The `validation` column in `paths.tsv` lists the assessments in path order.
The minimum is `weakest_validation`, or `NA` when any step lacks a tier.
When the evidence and calendar scores tie, the search prefers the path
with the higher minimum, even without a threshold. A V0 path takes
precedence over `NA`. Equal minima leave the choice to lexical path order.
The first route for each pair in `paths.tsv` supplies `best_path` and
`weakest_validation` in `candidates.tsv`. The candidate ranks still use
only the evidence and calendar scores. The existing `weakest` column
gives the evidence grade. Neither value assigns a tier to the endpoint pair.
A prior test appears in `prior_results` only if the provider included it.
An empty array leaves the earlier testing history unknown.

Record the policy, file digest, threshold, masks, depth and input digests
in the summary. Reuse cached paths only for identical inputs and search
settings. For each threshold report the number of eligible pairs,
isolates and connected components, the size of the largest component
and the number of missing pairs reachable within depth. Keep the same
people throughout. Count exclusions by reason and review coverage by
source. Compare the unrestricted graph with V0 first to show how many
pairs await review or were set aside. Compare V1 through V4 against V0
to measure the effect of progressively stricter checks.

## Catalog replay and pilot coverage

The following checks used [portable release
`d161a081`](https://github.com/dgoldman0/genetic-networks/tree/391045d15fde9d0aa19ca13ab1e7f0703609cfbc/releases/d161a081d1996c69996ca11a00ab9d09109cf79f7b9546dd69ac3633483f0ad3)
and Discovery revision `75a90640bd48023a0f104cccb9c9e1837e4c60ff`.
The release checksums and source manifest matched the files examined.
The calculations used `merged.jsonl` with `context/merged/pedigrees.jsonl`,
no register, no hidden pairs and at most two intermediaries.

**Restoring documentation.** Matching source arms to the merged rows by
unordered pair identified 32 replacements in Study 64 and one in Study 65.
Substituting the original documented arms in memory while keeping all
measured links raised those 33 grades from 3 to 4. The graph retained
the same 23,824 missing pairs and 93,744 shortest paths. Of the 127 paths
using an affected pair, one changed its minimum grade. That candidate
moved from evidence rank 1,716 to rank 1. This replay used the evidence
ordering, without a calendar comparison.

**Filtering traversal.** The graph had 7,337 usable pairs, including
3,806 with measurements. Of those measured pairs, 85 had no pedigree arm.
As a diagnostic, restricting traversal to measured pairs left 8,029
reachable missing comparisons. Using that restricted graph to decide
which comparisons were missing would also have nominated 1,107 pairs
already present in the pedigree records. This exercise tested the search
rule without assigning any validation tiers.

**Prior results.** Seven of the 23,824 missing pairs in the unrestricted
search already had a Study 64 result. Six had no qualifying global segment
and one lost support with local peers. A missing comparison in the graph
can have a measurement history outside it.

**Review coverage.** All 85 measured pairs promoted by Study 64 matched
a global result, a final decision and exactly one row for the selected
local comparison pool. Study 65 supplied diploid evidence and raw-read
summaries inside and outside the tested intervals for three pairs.
Two already had Study 64 segments. For the third, Study 64 retained the
documented relationship but withheld the link after the result changed
with the choice of peers. The later diploid test supports that pair
while leaving the sensitivity of the earlier screen unresolved.
Only 86 of the 7,337 usable pairs have
measured links from these studies. A threshold applied after reviewing
only those pairs would primarily show which groups the studies selected.

### First review of the archived measurements

The [Study 64 and Study 65 source manifest](https://github.com/dgoldman0/genetic-networks/blob/391045d15fde9d0aa19ca13ab1e7f0703609cfbc/releases/d161a081d1996c69996ca11a00ab9d09109cf79f7b9546dd69ac3633483f0ad3/manifest.tsv)
identifies the exact tables and revisions. The pilot rebuilt these
inputs under `pair-support-v1` and reproduced the original panel bytes.
It replayed decisions from archived numerical summaries. Genotype
decoding, segment calling and sequencing were outside this replay.

For Study 64 the global and selected regional results must meet the
four-way length threshold and both null comparisons. The replay checks
each required pool type and the exported tract count. This regional
selection is part of the primary decision. The stricter V2 criteria
require complete substitution-class coverage, positive kinship results
with all markers and with transversions, and an unchanged transversion
result after each chromosome omission. Incomplete support for these
additional checks leaves a reproduced screen at V1.

For Study 65 the replay matches both people through the source mapping
and checks their imputation quality. The policy requires the total length
of qualifying diploid segments to exceed both the study's small-population
expectation and three times the Chuiya control total. One control sample
fell below the imputation threshold, so the replay checks the raw-read
contrast in each qualifying control segment. For the focal pair, the
raw-read mismatch rate must be lower inside the reported segments on both
marker sets. The archive identifies sequencing runs. It leaves the
independence of the libraries unresolved.

These are retrospective review criteria. The two overlapping pairs have
diploid corroboration. Only one also meets the V2 prerequisites. For the
third pair, the earlier inconclusive screen remains visible alongside
the positive diploid result.

| Minimum tier | Eligible pairs | Largest component, people | Reachable missing pairs | Shortest paths |
| --- | ---: | ---: | ---: | ---: |
| No threshold | 7,337 | 491 | 23,824 | 93,744 |
| V0 | 86 | 8 | 33 | 36 |
| V1 | 86 | 8 | 33 | 36 |
| V2 | 48 | 8 | 15 | 15 |
| V3 | 1 | 2 | 0 | 0 |
| V4 | 0 | 1 | 0 | 0 |

These are cumulative counts on the same people with the same depth
limit. Another 85 pairs await resolution of earlier negative or withheld
findings, 7,166 remain unassessed and 39 identity holds apply throughout.
The first reduction mainly reflects which studies have been reviewed.
The change from V1 to V2 compares the same reviewed groups.

### Regional review and comparison

The extended review used the same source manifest, people, depth and
measurements. The catalog first reconstructed each regional study's
accepted intervals and matched its study IDs to registered people.
The review then matched a unique lead to its measured window. Both
the trigger and joint decision had to pass, with at least 11 forward
votes for that window. Both alleles had to show excess sharing.
Observed mismatches had to fall below expectation on both marker sets
for the main screen or on transversions for the transversion-only screen.

Across 31 panels, 3,154 pairs also had matching vote counts and window
coordinates when the study ran the schedule in reverse order. This
reproduces the screen at V1. The two orders use the same observations.
For 159 pairs in the Americas the archive records only the forward
schedule, so these positive calls remain at V0.

Catalog revision `a6b6a2614e0b9d26c18d4b9288492fd05e069c75` rebuilt the
source tables under the new policy. The candidate's `checksums.tsv` has
SHA-256 `99bfe1a22827139bb194d76241cb0eadd5c1e981b24f3d899a9df6ca76182a4c`.
On the corrected pedigree records the default exports from Discovery
0.8.3 matched revision `bfc13145d691824cc060c0b2fa58e7d09325270d` byte
for byte. Adding annotations preserved every existing field. Each row
below uses the same 13,713 people.

| Minimum tier | Eligible pairs | Largest component, people | Reachable missing pairs | Shortest paths | Missing pairs with continuous overlap |
| --- | ---: | ---: | ---: | ---: | ---: |
| No threshold | 7,337 | 491 | 23,824 | 93,744 | 315 |
| V0 | 3,399 | 269 | 6,915 | 12,884 | 66 |
| V1 | 3,240 | 269 | 6,803 | 12,727 | 63 |
| V2 | 48 | 8 | 15 | 15 | 8 |
| V3 | 1 | 2 | 0 | 0 | 0 |
| V4 | 0 | 1 | 0 | 0 | 0 |

At V1, 1,457 missing pairs required a longer route than in the unrestricted
search. Filtering the unrestricted list of shortest paths would lose them.
The last column counts pairs for which at least one eligible shortest path
has a common measured interval on one map. Even that overlap leaves
inheritance unresolved.

The V2 comparison depends heavily on which diagnostics the studies saved.
Only the pilot supplied both kinds of sensitivity check reviewed here.
Of the 3,853 unassessed pairs, 407 have measurements and 3,446 have only
pedigree records. The same 85 pairs still require review and the same
39 identity holds apply. A missing check gives no reason to reject a
relationship.

### Evaluating recovery

Verify the source artifacts and reproduce the decision rules for each
additional study before assigning credit. Keep unresolved calls and
results without links visible. Compare recovery at equal depth using
withheld known comparisons, unrelated controls and results stratified
by coverage and population. Withhold any evidence derived from the
target as well. A recovery exercise that leaves the target in a family
analysis tests graph reachability only. Predictive claims require
independent outcomes.
