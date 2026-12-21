# Can the known mother of one father distinguish the two fathers?

## Paired follow-up fixed before scoring

The [four-person experiment](../README.md) at
`44732019229b42f7d8fc8c98cfe227a103486125` left several pedigrees
plausible. B had children A and C. D fathered C. The unsampled father
of A could be D's full brother, son or father. Suppose an independent
record identifies a fifth, distinct person H as D's mother. Would
observing H's DNA help distinguish the three histories? The earlier
[one-marker calculation](../copies.py) predicts that A and H sample
the same ancestral copy with probability 1/8, 1/16 or zero respectively.
This follow-up reuses the same synthetic families. It tests that prediction
under simulated observation and recombination, with no empirical scores.

Use all 32 draws of each of the [five generating histories](../DESIGN.md#histories),
including ordinary full and half siblings. Compare each family with H
unobserved and observed. In both views assume H is D's mother. Exclude
`RLR_1` from both because A and C already occupy D's two parental positions.
In `LLR_1` identify the shared unsampled parent P5 with H. In the
brothers history H already parents both D and his brother. Supply the
remaining histories with the edge H to D. This leaves 11 simple and
three additional histories in each view. Use no further sex, age,
lineage or direction filters.

## What changes between views

Reuse the [original generator](../run.py), seed, 22 chromosomes, 512
sites per chromosome, allele frequencies, genetic positions, errors and
four observation columns including missingness. Recover the original
latent H where the simulator generated her explicitly (brothers and
father). When D was a founder, condition on D's second copy as the
one he inherited from H. Her other copy at each site is an independent
draw at that site's latent frequency. Sampling one of these two copies
at random per site integrates over which of H's two copies D inherited.
This construction relies on independent founder alleles across sites,
random single-copy sampling and the absence of further children of H
in these three generating histories.

Use a separate PCG64 stream initialized with the original seed, history
index, draw index and a final integer 5 for new randomness. Apply the
same 0.5% error rate and nested 90% and 40% retention probabilities to H.
Permit H to contribute only where at least two original people have
calls. Select all eligible sites and transversions independently as in
the original protocol. Require identical selected rows for each paired
comparison. Keep all four conditions separate. They reuse observations.

## Checks before interpretation

* Verify the archived experiment and its source digests. Test that
  marginalizing an unobserved H reproduces each of the 14 four-person
  scores on a linked numerical example to within 0.000000001 natural
  log units per chromosome. Check the predicted sharing with H and
  exercise the reporting rules on ties, near alternatives, missing
  calls, conflicting marker selections and chromosome sensitivity.
* Match the four-person map digests and the 14 corresponding total
  scores against the archive to within 0.00000001 log units in every
  fit. Stop on mismatch. Keep failed and insufficient fits visible.
  Reversing family order on one installation must reproduce all sorted
  result tables byte for byte.

## Outcomes and limits

The primary outcome uses the original identification criterion with
all eligible markers and 90% retention. The brothers history must be
alone within two natural log units of the best in at least 24 of 32
brother families and falsely alone in at most 3 of 64 families where
the men are father and son. Apply the criterion separately to each
view. Keep the original extra-path criterion as a secondary check
against ordinary full and half siblings. Count paired gains and losses
of a correct sole history, incorrect sole histories, exclusion of the
truth, unresolved fits and unique first choices for every condition.
A higher first-place count alone cannot satisfy the primary criterion.

Report every leader within 0.00001 log units, all histories within
two units, the gap to second place and sensitivity to dropping one
chromosome. Separate missing evidence, ties, close alternatives and a
single retained history. Flag disagreement between marker selections
and changes under chromosome omission. Report separately how often
both selections retain the same single history throughout all omissions,
including errors. This descriptive check uses overlapping observations.
It cannot change the registered criterion or supply a confidence
probability. Every result remains for review among supplied candidates.
The design assumes a correctly identified mother and shares the
generator's assumptions with the fitted model. It estimates neither
general pedigree accuracy nor the frequency of such relatives in a network.
