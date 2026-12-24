# Searching Y and mitochondrial lineages

**Archived design brief and initial validation record.** For the current user
guide—including direct search, bulk sweeps, union mappings, reference-tree
projection, audited crosswalks, and cohort extraction—see
[LINEAGE_SEARCH.md](LINEAGE_SEARCH.md).

This document preserves the pre-implementation brief, the initial
[five-panel comparison](#five-panel-comparison) that evaluated
[optional reference-tree projection](LINEAGE_SEARCH.md#compare-names-on-another-reference-tree),
and the original [validation design](#proposed-validation-after-registry-integration).

## Five-panel comparison

In the [public study of 763 historical people](https://github.com/dgoldman0/adna-cross-site-kinship/tree/9d4da187c0dc27063af6bd76316fdc3636d525d5/21_lineage_branches),
exact Y labels missed both documented father–son pairs at Zaflah.
Comparing broader and narrower labels along one branch recovered both.
A mitochondrial search from a daughter on Guam found eight people by
exact label and 79 by branch, including her mother. Across the five
panels, the number of distinct pairs matching in either system rose
from 3,495 to 7,785.

Use these results to find comparisons worth examining. Only 12 of
the 4,290 additional pairs already had measured autosomal segments in
the registry. Marker coverage varied even within the known family.
The [search and reproduction guide](https://github.com/dgoldman0/adna-cross-site-kinship/blob/9d4da187c0dc27063af6bd76316fdc3636d525d5/21_lineage_branches/REPRODUCE.md)
describes the alternative reference trees, the two search modes and
the separate read check. The projection leaves all source calls intact.

## Implementation brief

A researcher should be able to start with a person, discover others with
compatible paternal or maternal lineages across a panel, and see which
family hypotheses the evidence helps distinguish. A person with no measured
autosomal segment must still be searchable. This is a proposed extension to
Discovery 0.7.0 and Kinship 0.2.0. It develops the lineage question in
[cluster inference](CLUSTER_INFERENCE.md) independently of a full cluster fit.

Today a [panel link](genetic_network/model.py) represents one measured
interval. [Placement](genetic_network/engine.py) carries an overlap in base
pairs and centimorgans. A [pedigree arm](PEDIGREES.md#the-optional-file)
summarizes a reviewed comparison or relationship, and the
[Kinship marker reader](genetic_kinship/markers.py) accepts autosomes 1–22.
A Y or mitochondrial observation belongs to a person. Its usefulness for a
given comparison depends on the lineage tree, the assayed sites and the
proposed route of inheritance. Encoding it as a segment would invent a
genetic length. Encoding it as a genome-wide lead would lose the inheritance
rule and compete with other evidence on the same pair.

## First deliverable in Discovery

Implement a read-only lineage search in the standard-library package, with
a documented Python interface, a command-line example and synthetic tests.
Keep lineage observations in a separate, versioned file bound to the
canonical panel digest. Preserve schema 1, the existing commands and their
byte-for-byte results when the new input is absent. Use the following
contract as a starting design.

1. **Observations.** Identify a historical person or registered public
   participant, the system (nonrecombining Y or mitochondrial DNA), the
   source assay, observation ID, source reference and digest. Preserve the
   reported branch, tree and version, resolution, quality flags and whether
   the assignment came from an archive or a marker analysis. Allow a
   source-bound reference to the supporting and conflicting marker states,
   including build, orientation, missingness and callable sites. Raw calling
   and population calibration belong to the measurement study. A call count
   alone supplies no branch.
2. **Comparison.** Support exact reported labels as a first, explicitly
   limited lookup. For tree comparisons require a versioned parent map and
   reviewed aliases. Distinguish the same resolved branch, an ancestor and
   a more specific branch, conflicting well-supported branches, unresolved
   evidence and incomparable trees. A missing downstream call leaves the
   descendant open. Never infer ancestry from a string prefix. Flag conflicting
   observations of the same person and retain the sources for review.
3. **Search.** Return people, dated context, source panels, comparison state,
   shared resolution and evidence references. Show other evidence on the same
   pair separately. Allow a lineage-only starting point and backward searches
   even across disconnected autosomal components. Compare each candidate
   directly to the starting evidence. A coarse intermediate branch cannot
   connect two incompatible descendants. Keep shared branch membership
   grouped so that a frequent lineage does not create a dense set of
   independent relationship claims.
4. **Identity and exchange.** Enforce reservations, identity holds and masked
   comparisons. Reject foreign releases and unknown people. Deduplicate
   observations across assays and panels by reviewed identity and provenance.
   For a merged release require an explicit, verified mapping and rebinding
   to its digest. Preserve differing resolutions and flag disagreements.
   Provide a synthetic merge example and document the contract for registry
   maintainers. Changes to the registry and study panels belong in their
   own workspaces.

## Using a lead to test a pedigree

For each proposed pedigree, report where a continuous paternal or maternal
line is required, possible, excluded by the roles, or unresolved. A father
can transmit the nonrecombining Y to a son. A mother can transmit
mitochondrial DNA to a child of either sex. A son can show his mother's
mitochondrial lineage without passing it on. Evaluate unknown roles across
the possible assignments. Preserve uncertainty about missing generations,
dates, marker quality and mutations.

For example, two sons of one mother and different fathers can have different
Y branches. The same observations challenge a proposed shared father if the
branch assignments are reliable. A shared mitochondrial branch is compatible
with both full siblings and maternal half siblings. Show which hypotheses
remain open and which observation bears on each. Keep this assessment
separate from autosomal scores until there is a calibrated joint model.

## Acceptance checks

- Demonstrate a Y-only lead and a mitochondrial-only lead for people with
  no measured links. Include a pair with both systems, an existing segment
  and a recorded relationship. Recover every source once, with no change
  to segment counts, placement overlap, requests or the SQLite register.
- Test a broad branch with two distinct descendants, a renamed branch,
  an unresolved marker, a conflicting replicate, an incompatible tree,
  duplicate identities and a malformed or cyclic tree. Reordering inputs
  must preserve the results.
- Exercise father–son, mother–son, mother–daughter, a broken transmission
  path, an unknown parent, a date conflict, a hidden pair and a reserved
  person. Show that a shared label alone assigns neither a degree of
  relationship nor a date of common ancestry.
- Run `python3 -B verify.py` with the new tests and archived replays. Follow
  [the contribution checks](CONTRIBUTING.md) for any numerical or adapter
  changes. Document the supported commands, remaining limits and evidence
  format before describing the feature as available.

## Proposed validation after registry integration

*(Historical validation proposal, subsequently evaluated in the
[five-panel comparison](#five-panel-comparison) above.)*

After the next full registry update and integration, consider testing how
many paternal and maternal leads a reviewed branch tree adds to an exact
label search. Discovery already accepts [versioned trees](LINEAGE_SEARCH.md#prepare-lineage-evidence).
The potential gain is finding people across sites and centuries whose
samples resolve the same lineage to different depths.

The [published Zaflah pedigree](https://doi.org/10.1038/s41559-024-02322-x)
on Soqotra provides a positive control. [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW)
reports J-FT263689 for the grandfather I20694, J-M205 for his son I20695
and J-Y45546 for his grandson I20691. Exact labels miss both father–son
pairs. In a preliminary comparison using the [Yleaf tree](https://github.com/genid/Yleaf/blob/eaf7b30fd50ec015360f2e0d64b23be7e0929d2f/yleaf/data/hg_prediction_tables/tree.json),
J-FT263689 falls within J-Y45546, which falls within J-M205. All three
pairwise comparisons were compatible.

Check that mapping against the archive's YFull 12.03 assignments and
review the underlying markers for missing or contradictory calls. Compare
the two searches on the same people, including controls on separate
branches under one broad label. Count additional leads separately from
confirmed relationships. A shared branch alone cannot date a common
ancestor or establish a migration route.
