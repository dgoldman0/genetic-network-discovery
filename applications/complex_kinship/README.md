# Can four people reveal a second line of descent?

**When two children had the same mother and their fathers were brothers,
the model detected a relationship between the fathers in all 32 simulated
families. It never ruled out a father–son relationship between the men.**
These results use all eligible markers with a 90% chance of retaining
each call. None of the 64 families with ordinary full or half siblings
crossed the threshold for two distinct, related fathers.

[Registered design](DESIGN.md) · [Histories](outputs/models.tsv) ·
[Individual fits](outputs/fits.tsv) · [Counts](outputs/summary.tsv) ·
[Decisions](outputs/decisions.tsv)

## Which relationship did the simple model get wrong?

We simulated a mother B, her children A and C, and C's father D.
In the main test, A's father was D's full brother and was unsampled.
This makes the children both maternal half siblings and paternal first
cousins. They share more DNA on average than ordinary half siblings do.

The 12 simple histories along A–B–C–D cannot express that combination.
In 31 of 32 families the best simple history made A and C full siblings
and placed C as a parent of D. This reversal made B the grandparent
of her actual co-parent D. With three additional histories, the best fit
placed B and D as parents of C in all 32 families.

All three additions specify that B and D are C's parents. They differ
in whether A's father is D's brother, son or father. Choosing among
these supplied histories tests a particular explanation for the error.
An unrestricted search would have more ways to explain the observations.

The [Mödling study](https://github.com/dgoldman0/adna-cross-site-kinship/blob/be74f388b9e5bde5750023f668adcbdf782efbd7/18_joint_families/transversions/validation/README.md#one-family-with-two-paths-of-descent)
motivated this test. The same reversal of parent and child appears in
the first four positions of the [five- and six-person fits](https://github.com/dgoldman0/adna-cross-site-kinship/blob/be74f388b9e5bde5750023f668adcbdf782efbd7/18_joint_families/transversions/validation/outputs/assessment.tsv)
for MGS413–MGS289–MGS323 using all markers or selecting transversions
before spacing. The simulation shows how an omitted relationship can
produce this result. The published reconstruction remains provisional,
including a discrepancy in the reported maternal lineages. This pilot
used synthetic observations throughout and made no changes
to the recorded relationships or study counts.

## Detection and identification

We generated 32 families under each of five histories. The two controls
gave the children either the same father or unrelated fathers. The other
three histories each gave the children an expected relationship coefficient
of 3/8. We scored the same four people jointly under all 15 candidates,
following transmitted copies along 22 simulated autosomes. The scores
use neither dates nor sex. Each family supplied four overlapping views
of the same genetic draw, giving 640 fits from 160 families.

We counted an extra path when the best added history beat the best simple
history by more than two natural log likelihood units. We kept all
histories within two units of the best. For each primary test, the
[design](DESIGN.md#outcomes-and-limits) required at least 24 successes
in 32 families and at most three false positives among 64 controls.

| Primary test | Successes when fathers were brothers | False positives | Result |
|---|---:|---:|---|
| Detect an extra path | 32/32 | 0/64 full or half siblings | Passed |
| Retain only the brothers history | 0/32 | 0/64 father–son alternatives | Failed |

In those 32 families, the best added history beat the best simple one
by 25.05 to 57.40 units, with a median of 41.90. The brothers history
came first 17 times. A's father ranked as D's father 13 times and as
D's son twice. Every fit retained both the brother and father possibilities.
Fourteen also retained the son. The best simple history made the same
grandparent error in all 64 families generated under the two father–son
alternatives. An extra path was detected in all 64.

Even when the model correctly favored a simple history, it could get
the details wrong. Among 32 ordinary half-sibling families, 20 retained
more than one history and one retained only a wrong history. All 32
full-sibling families retained only their generating history.

| Call retention | Markers | Extra path when fathers were brothers | Extra path in simple controls | Brothers ranked first | Grandparent errors, simple → expanded¹ |
|---|---|---:|---:|---:|---:|
| 90% | All | 32/32 | 0/64 | 17/32 | 31 → 0 |
| 90% | Transversions | 32/32 | 0/64 | 15/32 | 14 → 0 |
| 40% | All | 32/32 | 0/64 | 18/32 | 14 → 0 |
| 40% | Transversions | 14/32 | 2/64 | 13/32 | 9 → 4 |

¹ The last column counts families where the leading history made the
grandparent error, out of 32 with fathers who were brothers. Under the
sparsest condition the simple model also called one pair of co-parents
siblings. Eighteen of those 32 families left the extra path undecided.
One full-sibling and one half-sibling control favored the extra path.

Every third marker was designated a transversion. Both marker types had
the same error rate. The sparse comparison tests loss of information
under random missingness. Ancient DNA damage and variation in preservation
among people would need separate tests. The generator shares the scoring
model's assumptions about allele frequencies, recombination and error.
The two-unit margin has no population calibration. These counts cannot
estimate the rate of finding distant relatives in a network.

## Why the three histories are difficult to separate

After inspecting the results, we [enumerated every transmission and
sampling choice](copies.py) at one marker. For example, the allele
sampled from A could come from the same ancestral copy as the one
sampled from B, with C and D each carrying a separate copy. There are
ten possible patterns of shared origin among the four sampled copies.
**All ten probabilities agree exactly across the three histories.**
This equality extends beyond the six pairwise means. In this model,
treating markers as independent would discard all genetic information
that distinguishes these histories. Their score differences come from
the way inheritance persists or changes along chromosomes.

An additional relative could break this equality. Suppose D's mother H were
independently identified and sampled. If the fathers were full brothers,
H would also be A's paternal grandmother. If A's father were D's son,
H would be A's great-grandmother. If A's father were D's father, H
would be unrelated to A under the stated assumptions. The probabilities
that a random copy from A and one from H trace to the same founder
copy at a marker are **1/8, 1/16 and zero**, respectively. These are
exact expectations under the stated pedigrees. Different copies can
carry the same allele.

A [paired follow-up](fifth_relative/README.md) added simulated calls
from H to the original families. With 90% retention and all markers,
the brothers history went from the sole answer in none of 32 families
to the sole answer in all 32. In 21 families the preference also
survived the transversion check and every chromosome omission.

## Reproduction

The [design](DESIGN.md) was registered before scoring at
`619ac1f9b4be397a41c2e2dd866732e3cad9ba46`. The [source digests](outputs/inputs.tsv)
identify the scoring code recorded at
`a4edd5b6470a712a3f6576b509ca43db8235d6d7`. The separate single-marker
calculation above was added after the registered comparison.

From the repository root, check the saved records and the single-marker
calculation with the Python standard library.

```sh
python3 -B -S applications/complex_kinship/verify.py
python3 -B -S applications/complex_kinship/copies.py
```

The verifier checks the sources, candidate histories, completeness,
assessments, counts, decisions and [table digests](checksums.sha256).
Each row of [fits.tsv](outputs/fits.tsv) includes the selected marker
digest, 15 log likelihood ratios relative to unrelated founders and
a digest of the per-chromosome contributions rounded to ten decimals.
`stable_omissions` counts how many of the 22 possible single-chromosome
omissions preserve the complete leading set.

The archived checks reconstruct the registered source files in a
temporary directory. [Replay instructions](registered/README.md) cover
the original command and packaging files and the distinction between
checking a new simulation and reproducing the archived bytes.

To run the numerical tests and regenerate the tables, use the
[Genetic Kinship requirements](../../genetic_kinship/README.md#installation).
The tests compare the joint recursion against direct sums over
transmissions and observed copies, and against all 12 simple histories,
with an absolute tolerance of 0.000000001 log units per chromosome.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B verify.py
python3 -B -m unittest discover -s genetic_kinship/tests
cd applications/complex_kinship
trial=$(mktemp -d)
python3 -B run.py --out "$trial/first"
python3 -B run.py --out "$trial/reverse" --reverse
python3 -B -S verify.py --outputs "$trial/first" --replay "$trial/reverse"
```

Both runs produced identical bytes in all six tables after sorting.
Each took 6.95 seconds on one worker, including compilation and
simulation, with peak memory below 81 MiB. The [recorded environment](outputs/environment.tsv)
used Python 3.13.18, NumPy 2.5.5, g++ 15.2.0 and the PCG64 generator
with seed 18272026. The 15 histories used 452 inheritance states in
total. To compare a rerun with the archive on the same installation,
use `python3 -B -S verify.py --replay "$trial/reverse"`. That check
includes the environment record and exact numerical output.
