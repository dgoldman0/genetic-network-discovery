# Genetic Kinship v0 phase review

**Accepted design, 23 December 2026; v0 implemented in `genetic_kinship.phase_review` (24 December 2026).**

For a nominated chromosome interval, how well can the observations distinguish
a change in shared inheritance from a switch in the reported order of two
chromosome copies? Where sharing is supported, can we tell which of the focal
person's two observed copies the group shares?

The numerical reference is [Study 40 at revision `c1caf83`](https://github.com/dgoldman0/adna-cross-site-kinship/tree/c1caf839291bdfb25e1d00b2f9b68b9995dfcea3/40_boundary_phase).
Use its corrected results, frozen settings and small synthetic examples.
In five families, the model located both a crossover and an introduced phase
switch within 0.5 centimorgans (cM) in the same 10 cM window in 14 of 21 cases
at 1.5 cM separation, 8 of 21 at 0.5 cM and 0 of 21 at coincidence. These
results motivate separate reports of event support, location and ordering.

## Scope and package

Provide an experimental, read-only Python array API for one supplied autosomal
window. Keep the existing package exports, commands, local copy and breakpoint
reviews, discovery thresholds, network records and work registers unchanged.
Defer command-line and network integration, automatic interval discovery,
larger groups, graph analysis, imputation of missing alleles, ancestral
sequence reconstruction and dating.

Use the **`genetic_kinship.phase_review` subpackage**. Register it in
[pyproject.toml](pyproject.toml). It must work with Python 3.10+ and NumPy
1.23+ alone, without a compiler, Discovery or a research checkout. Preserve
the standalone package boundary described in [Contributing](../CONTRIBUTING.md).

| File under `genetic_kinship/` | Responsibility |
|---|---|
| `phase_review/__init__.py` | Expose `review_phase`, `PhaseReviewConfig`, `study40_replay_config(layout)`, typed observations and immutable results. |
| `phase_review/validate.py` | Check the window, arrays, participant order, missingness, phase blocks and holdouts. |
| `phase_review/model.py` | Compute site likelihoods, inheritance and orientation states, and both inference models. |
| `phase_review/evidence.py` | Select markers, measure coverage, compare fits, explain uncertainty and review held-out alleles. |
| `tests/test_phase_review.py` | Exercise the numerical reference, independent calculations, safety checks and public interface. |

## Input contract

Accept only `PDS`, `PSS`, `PDDS` and `PPS` in v0. Require distinct, printable,
nonempty participant identifiers in column order. The first phased person
(`P0`) is the focal person. In `PPS` the second phased person is `P1`.

**Require typed observation wrappers.** Each holds integer arrays for the
same ordered markers. Reject untyped arrays at the public interface, mismatched
wrappers, floats, booleans as allele values and ambiguous missingness.

| Code and wrapper | Values at one marker |
|---|---|
| P · `PhasedDiploid` | Ordered pair of 0 or 1 alleles. Reject half-missing pairs. Internally encode as `2 * h0 + h1` after validation. |
| D · `UnphasedDiploid` | Dosage 0, 1 or 2. |
| S · `SingleAllele` | 0 or 1. Explicitly reject the legacy single-allele missing code 2. |

Use an explicit per-site boolean observation mask or the sentinel `-1`
(`(-1, -1)` for P). Never infer the observation type from the values.
Keep the original arrays unchanged.

- Require `marker_stage="unspaced"` and a half-open window
  `(chrom, start_cm, end_cm)` on chromosomes 1–22. Require finite increasing
  bounds, nonnegative start and span at most 1,000 cM.
- Require aligned marker arrays. Chromosomes must be ordered, base positions
  positive and strictly increasing within each chromosome, genetic positions
  finite and nondecreasing, and the transversion indicator `tv` boolean.
- Require nonnegative external reference allele counts `ones` and `zeros`
  excluding the participants. Reject empty references. Require at least
  14 reference alleles per retained marker by default. Compute
  `f = (ones + 0.5) / (ones + zeros + 1)`.
- Check supplied phase blocks for **every phased person** across the window
  before joint filtering. Reject missing block IDs at observed phased sites,
  multiple observed blocks or an explicit interior break, including across
  another person's missing observations. Require coordinate units on explicit
  breaks. Record unverified continuity when metadata are absent.
- Exclude the optional boolean `holdout_mask` before thinning and fitting
  in every view. Track original row indices. Count missing observations per
  person and use complete joint observations for scoring.

## Two complementary fits

Port the numerical definitions in Study 38's `likelihood.py` and Study 40's
`model.py` into the package. Preserve copy continuity across opposite-copy
bridges. Expect 18 inheritance states for PDS and PSS, 20 for PPS and 190
for PDDS. Use the 99-point frequency lookup indexed by
`clip(rint(100 * f), 1, 99) - 1`, symmetric per-allele error strictly between
0 and 0.5, and a bounded cache of at most 16 layout/error combinations.

1. **Sum-product dynamic programming** (`sumprod`) compares continuous sharing,
   a phase switch, an inheritance boundary, both events, and background or
   subgroup sharing. Allow either order and a shared cut. Use
   `max(16, round(span_cm / 0.125))` bins over the nominated window.
   Retain all five log scores, model weights, the full-interval margin,
   conditional boundary and switch distributions, side of sharing and
   the joint ordering distribution under the combined explanation.
2. **Factorial hidden Markov model** (`fhmm`) allows multiple switches and
   boundaries. Run its six restricted forward calculations and backward
   calculation separately. Report expected boundary counts, switch weights
   at each cut and expected switches **per phased person**, plus the sum of
   those expected counts. Preserve the original focal-only values for
   Study 40 comparison. Distinguish flips allowed by the transition prior
   in symmetric states from switches distinguishable in the observations.
   A switch in P1 alone must appear in P1's results.

Keep both calculations linear in grid size for a fixed state space. A model
preference describes compatibility with the observations. It cannot establish
which biological or technical process produced a change.

## Profiles and marker selection

**Keep the Study 40 eligibility floors in both profiles.** Require at least
16 transitions and 16 transversions, including at least two of each in
each half of the window. Allow stricter floors in ordinary use. Preserve
the original settings for exact replay. Insufficient evidence returns
`unresolved` with coverage counts and any available scores.

| Setting | Default review | Explicit Study 40 replay |
|---|---|---|
| Primary markers | Unthinned | Deterministic 0.01 cM bins per substitution class |
| Likelihood weight `tau` | 1.0 | 0.6 for PSS and 0.5 otherwise |
| Inheritance and phase rates per cM | 0.04 each | 0.08 each for PSS and 0.04 each otherwise |
| Decision rules | Unscaled composite scores, `calibrated=False` | Frozen pooled support floor 0.55 and support floor 0.05 in each substitution class for the pooled winner |

Use equal prior weights for the five sum-product explanations and a default
error of 0.01. Preserve the distinction between the Markov transition priors
and the sum-product class priors. Keep the original replay classification
separate from the diagnostic warnings. The study's calibration applies to
its benchmark conditions.

For replay, reproduce the appropriate selection order. The simulation and
modern family benchmark selected hash buckets 3 and 4 before joint filtering.
The historical challenge selected complete sites before hash thinning and
used the span of the original target markers. Keep that span convention
specific to historical replay. Check the selected positions as well as the
scores.

Report pooled, transition-only and transversion-only views. Show sensitivity
to thinning at 0.01, 0.05 and 0.10 cM and to error values 0.005, 0.01, 0.02
and 0.05. Record the layout, window, coordinate convention, eligibility,
priors, rates, thresholds, phase-block checks, marker counts and SHA-256
digests of selected indices. Spaced sites can remain correlated.

## Reporting and abstention

Keep separate judgments for event type, location, side, order and focal
copy. A boundary can be well supported while its location or the presence
of a nearby phase switch remains unresolved.

- **Coverage.** Report the observed joint span, uncovered flanks, largest
  internal gap in bases and cM, and nearest usable observations and counts
  per participant on either side of each proposed change. Distinguish gaps
  in one person's data from gaps affecting the group. Report when the
  spatial range extends into an uncovered flank, leave that bound open
  and retain raw grid bounds for inspection. A single mismatch cannot
  establish an endpoint.
- **Location.** Label ranges as model estimates. Study 40's nominal 90%
  boundary intervals covered the true position in 75.9–89.9% of trials
  averaged by layout. Require support for the combined model over both
  single-event models before reporting both events. Use joint ordering
  support. Two marginal location estimates alone cannot establish a joint
  event. Suppress uncertain sides and ordering.
- **Identifiability.** Explain which histories make identical predictions.
  Examples include a switch after the focal person loses all sharing,
  a coincident switch and opposite-copy crossover that can mimic a crossover
  in the other partner, and a shared change of inherited copy that can mimic
  a phase switch. Report sparse coverage, overlapping location ranges and
  weak separation as uncertainty. Overlap alone cannot establish mathematical
  equivalence. When events occupy the same cut, leave their order unresolved.
- **Model disagreement.** Always retain both fits and their numerical
  estimates. Flag a possible boundary mimicked by multiple switches when
  the single-switch fit favors a boundary and the multi-switch fit favors
  continuing sharing. Treat proposed warnings for more than 1.25 expected
  switches with fewer than 0.5 expected boundaries and high sharing, or
  more than 1.5 expected boundaries, as experimental heuristics. They have
  no independent calibration and cannot determine the event by themselves.
  In practice, modern high-coverage or partner-blinded phased carriers fit
  `5–10 cM` windows well under single-switch `sumprod`. Whenever modern
  phased carriers exist for a historical locus, prefer placing a modern
  carrier in `P0` (masking originally missing array sites) and supplying
  ancient participants strictly as raw `SingleAllele` observations (`S`).
  Reserve GLIMPSE2-imputed ancient `P0` layouts for ancient-only loci or
  four-way ancient-anchored checks, where higher natural switch rates per
  `10 cM` trigger `multi_switch_mimic` and can leave held-out focal
  orientation below `allele_min_orientation`; inspect unconstrained `fhmm`
  per-bin tracks alongside narrower windows (`2–6 cM`), and decompose
  four-way `background_subgroup` calls into three-person sub-trios to
  identify opposite-homolog bridges.
- **Focal copy.** Both models report per-bin support for sharing
  (`bin_common`), for a distinguishable shared copy (`bin_orientable`),
  and for focal column zero conditional on distinguishable sharing
  (`bin_col0`). Suppress the conditional score when its conditioning
  event lacks support. Even high support for one shared copy can leave
  the two focal columns equally likely.
- **Optional allele selection.** At a held-out heterozygous focal site,
  report its positions, substitution class, observed alleles and conditional
  column weights from both fits. Select an observed allele only with adequate
  sharing, orientable mass **and directional confidence**. Return
  `unresolved` for ties, weak direction or conflicting directions. No
  held-out participant call contributes to the fit.

Use explicit reasons for abstention, including conflicting substitution
classes, weak support and observational equivalence. Document and expose
any new reporting cutoffs as review settings. Study 40 did not calibrate
a new directional confidence threshold or a universal rule for empty flanks.

## Acceptance checks for implementation

1. Freeze compact, self-contained synthetic fixtures for all four layouts.
   Match Study 40 site log-likelihood ratios within `1e-12` and shared
   sum-product and Markov outputs within `1e-10`. Compare the original
   switch summary to P0's result. Verify new per-person and total switch
   counts independently.
2. Compare small grids of 6, 8 and 12 bins against explicit cutpoint-pair
   enumeration and full transition-matrix calculations. Include probabilities
   of orientations and transitions, along with overall likelihoods.
3. Swap each phased person's columns independently. Scores, event status,
   sharing and orientable mass must remain invariant. Swapping P0 complements
   its supported `bin_col0`. Swapping only P1 leaves P0's weight unchanged.
   Test a switch in P1 alone, one in each person and two in one person.
4. Exercise invalid encodings, duplicate IDs, reference counts, marker order,
   missing calls, known block breaks in either phased person, empty flanks
   and conflicting marker classes. Verify input bytes remain unchanged.
5. Test focal dropout, coincident opposite-copy changes, a continuing anchor
   with coincident events, and two switches mimicking a boundary. Check both
   locations within 0.5 cM **in the same window** on separated synthetic
   examples. Count unresolved cases explicitly.
6. Verify holdout disjointness in every view. Change held-out partner calls
   and confirm the fit stays fixed. Test absent sharing, two indistinguishable
   shared copies, and a focal person homozygous at every fitted site with a
   held-out heterozygote. Even with strong sharing support, a 50:50 orientation
   must yield no selected allele.
7. Install the package in a clean environment and run the new API outside
   the checkout without Discovery or study files. Run the repository verifier
   and the Genetic Kinship regression suite from the repository root.

```sh
python3 -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -B -m unittest discover -s genetic_kinship/tests
```
