# Can four sampled people reveal two paths of descent?

## Scope fixed before scoring

The reference is Genetic Kinship at `b8868d5ee831ca3d0697f9ed5e9914a58b2b1f31`.
This is a synthetic test of explicitly supplied pedigrees. The
[disputed Mödling family](https://github.com/dgoldman0/adna-cross-site-kinship/blob/be74f388b9e5bde5750023f668adcbdf782efbd7/18_joint_families/transversions/validation/README.md#one-family-with-two-paths-of-descent)
motivates the structure. Its reconstruction is provisional. No observed
genotypes, relationships, dates or empirical marker maps enter the scores.
Leave panel searches, role checks, thresholds, study labels and released
network files unchanged.

## Histories

Sample A, B, C and D, in that column order. B is the mother of A and C.
D is the father of C. Vary the father of A. Each row defines one generating
history. A missing parent supplies an independent founder contribution.

| History | Father of A | Additional links |
|---|---|---|
| half | An unrelated person | None |
| full | D | D also parents A |
| brothers | U, a full brother of D | G and H both parent U and D |
| son | U, a son of D | D parents U |
| father | U, the father of D | U parents D |

The two children share their mother in all five histories. When the fathers
are brothers they are also paternal first cousins. In the last three histories
the expected relationship coefficient between A and C is 3/8, and between
A and D it is 1/4. Test whether ordered observations can distinguish histories
even when every sampled pair has the same expected sharing.

Fit all 12 existing orientations and sibling alternatives along A–B–C–D,
then consider the same scores together with the three specified additions.
The simple truth labels are `LRL_` (half) and `LRL_0` (full). The added
choices specify which people share children, so this is a directed test
of those hypotheses. It cannot measure recovery in an unrestricted search.
Use no age, sex, parental direction filter or other score to narrow a fit.
Use one joint likelihood per candidate. Never sum overlapping pair, trio,
marker-set or window scores.

## Numerical checks before the simulation

1. Use one node per named person, including each unsampled ancestor. Reject
   cycles, unknown descendants outside the observed ancestry, repeated
   observation IDs, more than two distinct parents and oversized state
   spaces before enumerating transmissions. Repeated descriptions of a
   link add no observations. Check edge order, column permutations and
   shared ancestors, including a case with related parents.
2. Compare all 12 simple histories with the existing four-person recursion.
   For the two-path example compare linked sites against a separate sum over
   every transmission, sampled copy and possible founder allele. Check
   missing calls, chromosome resets, expected pair sharing, and loss of
   information when a branch is unobserved. Require absolute error below
   0.000000001 per chromosome in unrounded log likelihoods. Use the same
   tolerance for expected sharing. Check that moving calls along a linked
   chromosome can change the fit despite unchanged counts.
3. Run the existing package and network tests. Stop scoring on failed
   numerical controls. Repeat the simulation with reversed case order
   and require byte-identical sorted result tables on the same installation.

## Synthetic families and markers

Generate 32 independent draws per history in table order, 160 families
total. Seed NumPy PCG64 separately for each draw using the integers
`[18272026, history_index, draw_index]`, both indices zero-based. Use a
gene-drop generator separate from the scoring recursion. Draw each
founder copy once per site. Transmit chromosomes with independent Poisson
crossovers at one per 100 centimorgans and a uniform starting copy. Pick
one of each sampled person's copies at random per marker. Flip calls
independently with probability 0.005.

Use 22 synthetic autosomes with 512 markers each, spaced 0.25 centimorgans
apart from zero. Every third site starting with the first on each chromosome
is a transversion. Cycle outside allele counts 6, 12, 20, 28 and 34 out
of 40 within each chromosome. Draw each site's frequency from the beta
posterior with 0.5 added to each count. Apply the existing two-call
eligibility and independent 0.05-centimorgan spacing to all markers and
to transversions. A uniform draw per call supplies nested masks retaining
90% or 40% of calls in expectation. Reuse each family's genetic draw
under both masks and both marker selections. Report missing or insufficient
data explicitly and retain the original denominators.

## Outcomes and limits

For each fit keep the scores by history, marker counts, the leading set
(tolerance 0.00001 natural log units), and the set within two natural log
units of the best score. Retain a digest of the per-chromosome values and
count how often the lead survives omitting one chromosome. Report the
following separately by generating history, coverage and marker selection.

* **Detecting an extra path.** Compare the best added history to the best
  simple history. Record the numbers favoring either set by more than two
  units and the number left open. The primary comparison uses the 90% mask
  and all markers. A signal worth further simulation requires a decisive
  added path in at least 24 of 32 brother cases and at most 3 of 64 simple
  controls. These are pilot criteria, without population calibration.
* **Identifying the history.** Count unique correct first choices, correct
  sole answers, wrong sole answers, true histories outside the margin,
  unresolved fits and ties. Count which of the three extra histories wins
  on each truth. To call the brothers distinguishable in this pilot, also
  require the brothers alone within the margin in at least 24 of 32
  brother cases and falsely alone in at most 3 of 64 son and father cases
  under the primary condition. A second path can be detectable while the
  specific route stays unresolved.
* **Consequences of omitting the extra path.** B and D are co-parents
  in all simulated truths. Compare how often the simple and expanded
  leading histories instead place B and D as grandparent and grandchild
  or siblings. Record ambiguous or tied alternatives separately.

The remaining conditions test sensitivity. Repeated masks, marker
selections and chromosome omissions are dependent. Simulations share
the fitted allele-frequency, error and recombination assumptions. No
empirical family, general accuracy, new link, date, distant-relative
detection rate or production change follows from this experiment.
