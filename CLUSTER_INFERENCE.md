# Proposed cluster-wide joint relationship and dating inference

Cluster-wide inference remains a proposal. The separate [Genetic Kinship
package](genetic_kinship/README.md) fits supplied trios and simple
parent–child paths of up to six people. An experimental Python interface
also compares small pedigrees with shared ancestors specified in advance.
In a [four-person simulation](applications/complex_kinship/README.md), the
fit detected a second line of descent more reliably than it identified
how the two fathers were related. Adding [the mother of one father](applications/complex_kinship/fifth_relative/README.md)
helped distinguish the histories when her identity was known. Sparse
observations often left alternatives open. Searching a cluster for
pedigrees and jointly estimating dates remain open problems.
The [panel format](FORMAT.md),
SQLite register, queues and read-only [pedigree commands](PEDIGREES.md)
are unchanged.

## What can a group of relatives tell us?

The existing search can follow a connected component and test the dates along
a route. The pedigree command compares three people's possible roles. A
separate measurement study can fit their genetic observations jointly.
Consider extending a path A–B–C to D. If B is the parent of both A and C,
the two children may share one parent or both. If B is the child of A and
parent of C, the endpoints are grandparent and grandchild. If A and C are
both parents of B, they may have no recent common ancestor. Each history
can give the same two parent–child links.

D could distinguish these histories by sharing a particular parental copy
or by ruling out a generation on chronological grounds. The question is
how often an additional relative narrows the set of plausible histories
while keeping the correct one. Four kinds of information matter.

1. **Relationship degree.** Represent uncertain degrees by the inheritance
   paths that could produce them. Check all pairs, including measured zeros.
   Relatives on different sides of B need not be related to one another.
   Triangle inequalities on estimated degrees could exclude valid families.
   Model the probability of missing segments given the assay, coverage and
   proposed relationship. Distinguish a measured zero from missing data.
2. **Local chromosome copies.** At each overlapping region test whether two
   relatives share the same or opposite copies in a third person. Either
   labeling of two unphased copies may fit. Carry that ambiguity forward,
   allow inherited copies to switch with recombination and reset at chromosome
   boundaries. Assign a parental side only with evidence tying the copy to a
   parent. A two-coloring can check local consistency. It cannot assign a
   common maternal or paternal color across chromosomes on its own.
3. **Chronology and lineages.** Give each observed or missing person one
   birth year throughout a proposed pedigree. Test whether sex, mitochondrial
   and Y-chromosome evidence support the relevant lines of descent. Track
   uncertainty in lineage resolution, specimen identity and dates.
4. **Genetic dating across loci.** Ask how many distinct transmissions and
   recombination events the observations can distinguish. Several relatives
   can inherit the same ancestral event. Estimate generations and calendar
   years separately, stating which ancestor or inheritance event is being
   dated and how the generation model connects those quantities. A single
   short interval connecting a living group to a well-resolved ancient family
   still provides little information about the age of that connection.

## Search and measurement

The discovery library stays read-only and uses the Python 3.10+ standard
library. A future command such as `python3 -m genetic_network.pedigrees PANEL
--cluster ...` could read the panel, evidence and date overrides, shortlisting
tables and score reports. The external measurement study would own the
genotype or alignment data, ordered caches, reference populations and
calibration protocol. It could use Genetic Kinship for the joint likelihood
calculations and simulations within its supported models. It would return scores
bound to the precise candidate pedigrees, observations and model version.
A search without those returns can only nominate configurations for testing.

### Stage A. Find candidate histories

Start with all admissible orientations for small groups of four. Enumerate
them exhaustively as a reference before introducing approximate search.
For larger components, group well-supported parent–child and full-sibling
relationships into **reversible** nuclear-family blocks. Keep the evidence,
possible orientations and alternatives that would split each block. Reopen
a block if another relative or a date conflicts with it. Preserve identity
holds. Exclude a pedigree on a hard constraint only if its underlying
evidence and assumptions justify that exclusion.

Include half siblings, children with different co-parents, unsampled parents,
unrelated endpoints, pedigree collapse and multiple paths of descent.
A connected group can contain several families. Mark unsupported structures
as outside the model and permit an unresolved result. Pair and trio fits,
local copy consistency, segment summaries and temporal feasibility can
prioritize configurations. For larger searches compare deterministic beam
search or factor-graph approximations against the exhaustive reference.
Report which candidates were pruned and how often this loses a viable answer.

### Stage B. Fit the observations jointly

For each finalist evaluate one inheritance model over the ordered markers.
Enter each underlying observation once. A pair in a quartet occurs in two
different trios. Adding their log likelihoods to the pair score would reuse
the same calls. Segment calls, copy assignments and reconstructed parental
alleles derived from those calls carry the same dependency. Keep their
provenance through every transformation. Use them as diagnostics or
shortlisting evidence unless the joint model accounts for their dependence.

Integrate uncertain genotypes, missing alleles, founder frequencies and
transmission states. Share each ancestral copy and meiosis wherever it
recurs in the pedigree. Use genetic distances for transitions and allow
for background sharing estimated from coverage- and population-matched
families. Stress the assumptions about unobserved ancestry and correlated
founders in endogamous populations. A background term estimated from the
same calls needs its own dependence model.

For larger families where exact fitting is impractical, identify any
composite score explicitly. Calibrate it separately by family size,
topology, overlap and population background. Withhold probability claims
and dating intervals where that calibration fails. Report the histories
within a predeclared score margin, alongside all-marker and transversion
fits and leave-one-chromosome-out stability. A fixed margin describes a set
of competing fits. Calling it a credible set requires a probability model
and evidence of calibration. Preserve unresolved distinctions such as a
paternal uncle versus a paternal half-brother.

### Dates and their dependence

Record the source and dependency group of each date. Distinguish direct
radiocarbon observations, archaeological context, age at death and estimates
derived from relatives. Use calibrated distributions where available and
record any uniform-range approximation. Integrate a shared burial context
once, allowing distinct individual dates within it. Withhold kinship-derived
dates from independent validation of the same links. Reconstruct them from
their original evidence in a joint model or compare them separately in a
sensitivity analysis.

The current tree calculation of `log_dates` conditions on a root and a
lag model. Multiple paths can constrain the same birth year. Normalize the
calendar model for every topology, including loops and additional parents.
Check small cases by direct enumeration. Compare genetic evidence alone,
chronology alone and the joint result on the same people. Report both
feasible bounds and any calibrated intervals with their assumptions.

## Two levels of release-bound caching

Each cache identifies the canonical panel SHA-256 digest, person and assay
order, marker filter, genome build and map, input manifests, reference
selection, observation and error model, format version and payload digest.
Include the holdout mask and the pedigree or date override digest wherever
they affect the calculation. Invalidate affected products on any mismatch.

* **Summary tables for shortlisting.** Keep `pair_stats.tsv` with joint site
  counts, mismatches, weighted expectations and segment coordinates and
  lengths by chromosome or window. Keep `triad_stats.tsv` with ordered roles,
  integer contingency counts and missingness. Keep zero-overlap records.
  These summaries cannot generally reconstruct the joint likelihood.
* **Ordered evidence for final fits.** On the measurement side retain
  chromosome, physical and genetic position, allele coding, individual
  observations or genotype likelihoods, missingness, reference counts,
  quality, error and phase information needed by the model. A lossless
  representation of these inputs is acceptable after replay against the
  original data. Require unique observation identities and preserve marker
  order and gaps across window boundaries. Bind the returned per-chromosome
  scores and omission diagnostics to the ordered evidence and candidate set.
* **Calibration records.** Bind `background_stats.tsv` to the reference
  exclusions, matched strata and detection model. Bind `sim_calibration.tsv`
  to the release, cluster, tested model, generator, random seeds, selection
  rules and thresholds. Keep calibration families separate from evaluation.

## Computing and reproducibility

Start with a deterministic CPU reference. Benchmark time, memory, transfer
and replay costs before choosing hardware. The following are candidates
for measurement, with no performance guarantees.

| Operation | First implementation | Potential acceleration |
|---|---|---|
| Reversible grouping and local copy checks | Sparse graph search on CPU | Measure pruning losses before scaling |
| Pair and trio counts | Cached integer counts on CPU | At cohort scale, test GPU or NPU integer matrix products with a fixed pivot state, exact missingness masks and overflow checks |
| Calendar calculations | CPU convolution and exact small cases | Cache date profiles and lag tables by date inputs and model |
| Joint genetic fits | CPU recursion over ordered observations | Profile compiled workers and repeated state calculations before moving any likelihood arithmetic |
| Pedigree and dating simulations | Independent draws with reproducible seeds | Test batched GPU gene drops with a deterministic stream per draw |

Keep accelerators optional and outside the library. Check integer results
against an independent CPU calculation on all autosomes and marker sets.
Retain deterministic CPU reductions for floating-point scores and dates
unless another implementation reproduces their order and output exactly.
Every accelerated run needs a CPU-only replay path.

## Validation before a production change

Pre-register the cohorts, controls, masks, statistics, margins, numerical
tolerances and decision thresholds in each measurement study before scoring.
A numerical success and an improvement on withheld families answer different
questions. No search rank, queue or network link changes automatically.

1. **Four-person reference.** Compare short examples with exhaustive
   inheritance enumeration. Recover pair and trio fits when observations
   are withheld. Require invariance to duplicate evidence descriptions,
   unchanged scores after ordered cache replay and rejection of invalid
   keys. Include examples with identical pair and trio counts but different
   four-person observations, and with identical counts but different marker
   order. Compare every approximation with exact scores and quantify loss
   of correct histories during pruning.
2. **Documented families.** Hide directions, degrees and derived evidence
   in multigeneration families, including Vienna Basin and Mariana Islands
   examples where the required observations exist. Compare pair, trio and
   larger fits on the same markers. Separate conditional tests with known
   links from recovery of hidden links. Hold whole families out of tuning.
   Report per-class recovery, wrong unique calls, unresolved cases, set
   sizes, coverage and low-overlap degradation. Measure any discovery gain
   at equal review budgets.
3. **Sparse and conflicting evidence.** Use the Lake Sevan families to
   examine competing chronologies, missing people and ambiguous second-
   through fourth-degree connections. Check the actual connected groups
   before specifying a four-person test. A regional panel can contain
   several disconnected families. Preserve known ambiguities when the
   added observations fail to distinguish them.
4. **Endogamy and false certainty.** Use matched background groups,
   substituted relatives and multiple descent paths, including an
   Erfurt–Tàrrega stress test. Quantify exclusions of the true relationship
   when the fitted model omits a connection or an assumed link is wrong.
5. **Dating.** Withhold independent dates and simulate known birth years
   and ancestry times under matched and misspecified generation and
   sampling models. Measure absolute error in years, interval width,
   coverage at a stated level, balanced accuracy and per-class recovery.
   Require improvement over the calendar alone with acceptable coverage.
   Leave ages unreported for settings that fail the registered thresholds.
