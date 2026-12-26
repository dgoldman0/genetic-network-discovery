# Proposed validation for pedigree paths

How much of a family network remains connected if every comparison along
a path must meet the same standard of validation? Consider two documented
relatives. A later study measures a segment they share. Under the
[current scoring rules](genetic_network/pedigrees/chains.py), the
documentation alone earns grade 2, the measurement alone earns grade 3
and the two together earn grade 4. Both studies could have used the same
sequencing reads.

Keep that grade to describe the available evidence. Add a separate tier
for the checks the pair has passed. This proposal covers the catalog
merge and the read-only [chain search](PEDIGREES.md#search-through-several-people).
The new file and options described below are unimplemented.

## Preserve the observations at merge time

An *arm* records what is known about one step between two people. The
[portable catalog](https://github.com/dgoldman0/genetic-networks/blob/391045d15fde9d0aa19ca13ab1e7f0703609cfbc/catalog.py)
lets a later `screen_segment` replace a `recorded` arm. It also
keeps the first arm when another source supplies the same label and
parent. Both rules can hide evidence in the merged family record.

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

The proposed `pair-support-v1` policy assesses the case for using a pair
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

These are proposed review criteria. No probability of kinship or error
rate follows from a tier. Keep the individual results visible even when
a prerequisite is missing. For example, a successful diploid check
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

Publish a separate UTF-8 JSON Lines file, for example
`context/merged/validation.jsonl`. Leave [schema 1](FORMAT.md#input-panel)
and the [pedigree row fields](PEDIGREES.md#the-optional-file) intact. An
older client can use the reconciled arm without reading the new file.

| Record | Required content |
| --- | --- |
| Header | File format version, validation policy ID, canonical panel digest, pedigree evidence digest and optional register snapshot digest. |
| Pair | Canonical IDs `a < b`, contributing arm and link references, checks and status (`held`, `unassessed`, `review`, `rejected` or `retained`). Include the current review when one exists. |
| Check within a pair | Stable ID, claim and scope, test kind, protocol and version, source artifact and row, input identities for both people, outcome and dependencies on other checks. For an interval include the link reference, map and span. |
| Review within a pair | Decision, public review reference, rationale, any primary result, required checks, checks admitted for each criterion and any superseded decision. Identify the checks and inputs compared for independence. |
| Optional prior result | For a comparison with no arm or link, record the two IDs, test, outcome and source reference. This record supplies no tier or edge. |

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

## How the search would work

Limit the first interface to `genetic_network.pedigrees --chains`. Preserve
the existing outputs and ranking for identical inputs without new options.
The proposed `--validation FILE` adds annotations alone. With that file,
`--min-validation V0` through `V4` would also restrict traversal. Reject
a threshold without a file. Even V0 excludes `unassessed`, `review` and
`rejected`. Omit the threshold to see those comparisons in context.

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

Add the ordered per-step assessments and `weakest_validation` to
`paths.tsv`. Compute the minimum only if every step has a tier. Otherwise
report `NA` with the individual reasons visible. In `candidates.tsv` take
the value from the selected path, even when a tied route has a higher
minimum. Preserve `weakest` as the existing evidence grade. The minimum
describes the steps on that route. It confers no tier on its endpoints.

Record the policy, file digest, threshold, masks, depth and input digests
in the summary. Reuse cached paths only for identical inputs and search
settings. For each threshold report the number of eligible pairs,
isolates and connected components, the size of the largest component
and the number of missing pairs reachable within depth. Keep the same
people throughout. Count exclusions by reason and review coverage by
source. Compare the unrestricted graph with V0 first to show how many
pairs await review or were set aside. Compare V1 through V4 against V0
to measure the effect of progressively stricter checks.

## What the existing records can test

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
with the choice of peers. A review of that pair should explain what the
later diploid evidence resolves. Only 86 of the 7,337 usable pairs have
measured links from these studies. A threshold applied after reviewing
only those pairs would primarily show which groups the studies selected.

## Implementation and acceptance

1. **Correct the catalog merge first.** Select the new merge rule through
   a versioned input in the release manifest. Preserve the original rule
   for replaying older releases. Rebuild the example above from the same
   inputs. Require identical measured panel bytes, interval references,
   hold sets and adjacency, with exactly the expected arm changes. Check
   permutations of contributing sources, duplicate reports, conflicting
   directions and holds with measured links. Publish changes only in a
   new release. This step needs no genotype calculations.
2. **Pilot the evidence review.** Join Study 64's `final_disposition.tsv`,
   `stage2_global_summary.tsv` and `local_sensitivity_summary.tsv` by
   pair and, where applicable, local pool. Use Study 65's provenance
   mapping to join its pair and raw-read tables. Review the 86 distinct
   measured pairs alongside negatives, withheld results and holds. Check
   whether the stored inputs support replay and whether libraries overlap.
   Count gaps explicitly. Extend the audit by source after reviewing the
   pilot. A count of matched rows establishes availability alone.
3. **Test the reader and search.** Require identical legacy exports without
   the options. Test stale companions after an arm-only change or new
   return, repeated inputs, missing prerequisites and contradictory
   decisions. Exercise the longer route above, equal shortest routes,
   measured-only pairs, masks, holds, incompatible maps and an empty
   filtered graph. Compare small graphs against exhaustive path lists.
   Verify that panels and registers stay unchanged and no work is issued.
4. **Evaluate usefulness separately.** Withhold known comparisons and
   evidence derived from them before assessing recovery. Include unrelated
   controls and report results by coverage and population. A hidden edge
   whose supporting family analysis still used that comparison tests
   graph reachability only. Predictive claims require independent outcomes.
