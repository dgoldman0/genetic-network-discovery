# Predict a child's recorded allele across a gap in the parent

Two contributors may share different chromosome copies with a parent.
Genetic Kinship estimates both parental copies from the three people's
observations. It then uses the child's calls on either side of a hidden
interval to estimate which copy the child inherited.

The default follows the [Atlas pilot](https://github.com/dgoldman0/genetic-pattern-atlas/blob/3ec19a14baeee7f9e6a19f270c3a3574e3b7e329/reconstruction/DESIGN.md).
The experimental extension lets a study ask two questions separately.
Do rarer markers improve predictions at the original targets? Can the
model predict additional observations where the pilot lacked coverage?
**Predictive performance at rarer markers remains untested.**

## Prepare the observations

Use Genetic Kinship 0.2.7 with NumPy. For a registry study, first
[check identities](../IDENTITY.md) with Discovery 0.10.0. Keep the child,
parent, both contributors and the study's excluded relatives out of the
reference pool. Record the source collection, roster, exclusions, marker
order and map. The numerical interface cannot check identities in
anonymous arrays or recover counts after a frequency filter.

Use a 24-centimorgan window divided into 24 consecutive blocks of one
centimorgan. Supply all markers after the study's map and quality checks
and **before** its reference frequency filter. In the
[Atlas reader](https://github.com/dgoldman0/genetic-pattern-atlas/blob/3ec19a14baeee7f9e6a19f270c3a3574e3b7e329/reconstruction/panel.py),
`region` already removes markers. A new fit needs the columns and
outside profiles before that step.

Every column refers to the same marker throughout. A call is an integer
dosage of 0, 1 or 2 copies of the first allele, with 3 for missing.

| Input | Contents |
|---|---|
| `outside` | One row per admitted reference person |
| `donors` | Three rows in order of parent, contributor A, contributor B. Order contributors by identifier to resolve coverage ties. |
| `block` | Sorted integers 0 through 23, one per marker. Empty blocks are allowed. |
| `flank` | One child dosage per marker. Set **every** position in blocks 8 through 15 to 3, even at excluded markers. The predictor rejects visible central calls. |
| `available` | Boolean vector marking where a child observation exists. Only the center matters. Omit it to predict all covered gaps regardless of child availability. |

```python
from genetic_kinship.reference import reference_counts
from genetic_kinship.reconstruction import FrequencyModel, prepare, reconstruct

counts = reference_counts(outside)
pilot = reconstruct(prepare(counts), donors, block)
baseline = pilot.predict(flank, available=available)

# Illustrative settings for exercising the code.
model = FrequencyModel(error=.02, drift=.02, log_cap=1.)
ref = prepare(counts, mode="extend", model=model)
expanded = reconstruct(ref, donors, block)
fixed = expanded.predict(flank, available=available, target_mask=ref.common)
wider = expanded.predict(flank, available=available)

frozen = reconstruct(ref, donors, block, fit_mask=ref.common)
projected = frozen.predict(flank, available=available)
```

If counts are already available, use `prepare(k, n, ...)`. Here `n` counts
observed people and `k` counts first-allele draws, with half a draw per
heterozygote. The reference model uses the resulting fractional counts
in the log likelihood. Preserve the allele direction even when the first
allele is more frequent. Reuse the prepared reference while the counts,
marker order and settings stay fixed.

## Choose the comparison

All modes require at least ten observed reference people per marker.
The pilot defines common markers by the inclusive interval 0.05 through
0.95 for the smoothed frequency `f = (k + 0.5) / (n + 1)`.

| Mode | Common markers | Additional markers |
|---|---|---|
| `pilot` (default) | Fixed founder frequency `(f − 0.02) / 0.96` and 2% observation error | Excluded |
| `extend` | Same calculation as the pilot | Integrate the frequency distribution where both alleles occur |
| `integrated` | Integrate the frequency distribution | Integrate where both alleles occur |

The two experimental modes require an explicit `FrequencyModel`. Both
exclude uniform references unless `include_uniform=True`. A uniform
reference can reflect limited sampling. Report those predictions separately.

In the example, `fixed` uses additional markers for sharing and transmission
while keeping the original central targets. Compare only supported cases
with identical target indices. `wider` also admits additional targets.
`projected` uses the original common-marker fit and flanks. The model
still uses the contributors' calls at each added target to estimate its
alleles conditional on the frozen sharing probabilities.

All masks are boolean vectors in the original marker order. `fit_mask`
selects evidence for the sharing states. `flank_mask` selects observations
for the child's transmission and defaults to the fit mask. `target_mask`
selects central gaps and defaults to all eligible markers. Each mask
intersects `ref.eligible`. To restrict additions to at least two carriers,
use `ref.common | (counts.minor_profiles >= 2)` in the relevant masks.

## Read the output

A target requires a missing parental call and at least one observed
contributor. The single-contributor comparison chooses the person
covering more selected parental gaps before consulting child availability.
A tie goes to A. Each flank counts observed child calls with any of
the three donors observed. The default `minimum=20` applies separately
to the left flank, center and right flank. When any part falls short,
`supported` is false and all methods return empty arrays. `coverage`
retains the three counts.

`indices` maps predictions back to the original columns. Each row of
`transmitted` gives the probability that the parent transmitted the first
allele. Each row of `observed` gives the probability of recording it in
a random draw from the child. Use the latter for comparison with observed
calls. The six rows follow `METHODS` in this order.

| Row | Prediction |
|---|---|
| `joint` | Both contributors and the child's flanks |
| `single` | The independently fitted contributor chosen by coverage, identified by `best` (0 for A, 1 for B) |
| `pool` | Equal average of the available single-contributor predictions at this marker |
| `population` | The reference distribution alone |
| `direct` | Average recorded contributor draws under one shared copy, with a one-quarter chance of sampling the transmitted founder |
| `no_flanks` | The joint fit with equal odds of transmission from each parental copy |

`fit.probability` holds the 16 sharing probabilities for each block in
`STATES` order. For each marker and state, `fit.alleles` gives two
parental probabilities and `fit.other_parent` gives the predicted
frequency for a draw from the other parent. Ineligible marker values
are undefined (`NaN`). These quantities stay fixed across calls to
`predict`.

## How uncertainty enters the calculation

At an integrated marker let `q` be the cohort frequency and `r` the
reference error. The observed frequency is `g = r + (1 − 2r)q`.
Weight each prior value of `q` by `g^k (1 − g)^(n − k)`. The default
Jeffreys prior is Beta(½, ½). Numerical integration uses Gauss–Legendre
quadrature after the substitution `q = sin² θ`. Supply
`Prior(frequency, weight)` for a discrete prior with specified masses.
An incompatible prior and reference raise an error.

Conditional on `q`, distinct founders at the marker share a local
frequency `p`. With drift `F` between zero and one, the Balding–Nichols
model draws `p` from Beta(`Mq`, `M(1 − q)`) with `M = (1 − F) / F`.
At zero drift, `p = q`. The endpoints zero and one remain fixed.
Thus even different founder copies can carry correlated alleles.

For each distinct count pair, the code integrates the eight moments
`E[p^j (1 − p)^(7 − j)]` for `j` from 0 to 7. Six draws cover every
founder assignment for the three donors. The seventh gives the
conditional probability for an independent draw from the other parent
after observing the donors in each state. For transmission probability
`t`, conditional other-parent probability `u` and observation error
`e`, the recorded-draw probability is `e + (1 − 2e)(t + u)/2`.

The pilot's 16 sharing states, transition probabilities and averaging
over uninterrupted runs remain fixed. Each heterozygous donor or child
call contributes the average likelihood over its two possible draws.
An optional `log_cap` limits each additional marker's natural log
likelihood ratio against no sharing and its log odds between parental
copies. The block calculation then multiplies each sum by 0.25 and
clips it to ±6. Correlated markers still enter a composite likelihood.

`FrequencyModel()` uses 2% error for observations and reference calls,
zero drift and no marker cap. Set `reference_error` separately if
needed. These choices and the example settings are uncalibrated. Estimate
and freeze settings on separate data before comparing predictions.
Keep the pilot's original inputs for replay. For a comparison after
identity screening, use the same screened reference for both models
and report any changes in coverage.

## Reproduce the software checks

Run from the toolkit root. The example uses generated inputs and
withholds the entire center. It measures computation and selection,
without estimating prediction accuracy.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B -m examples.reconstruct_parent --benchmark
python3 -B -W error -m unittest genetic_kinship.tests.test_frequency genetic_kinship.tests.test_reconstruction
```

The [example](../examples/reconstruct_parent.py) times 50 warm runs on
2,400 markers. It reports reference preparation, donor fitting and
prediction separately. Peak traced allocations exclude input generation
and the interpreter's existing memory.

To compare the default model with the [original implementation](https://github.com/dgoldman0/genetic-pattern-atlas/blob/3ec19a14baeee7f9e6a19f270c3a3574e3b7e329/reconstruction/copies.py),
set `ATLAS` to that checkout. The [comparison](../applications/atlas/check_reconstruction.py)
checks the source digest and uses 40 synthetic windows. It requires
matching target indices, contributor choices and a maximum absolute
difference of 10⁻¹² in state, copy and prediction probabilities.

```sh
python3 -B -W error -m applications.atlas.check_reconstruction --atlas "$ATLAS"
```
