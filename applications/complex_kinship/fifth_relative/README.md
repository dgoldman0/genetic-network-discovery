# What the mother of one father adds to a pedigree fit

**Adding DNA from the mother of one father helped distinguish whether
the two fathers were brothers or father and son.** With four people,
the fit singled out the correct history in 12 of 96 simulated families.
With five people it did so in all 96. This comparison used all eligible
markers and a 90% chance of retaining each call.

The stricter review reported a stable preference in 73 families. It
left 23 families open because the transversion fit admitted another
history or a chromosome omission changed the result.

[Registered design](DESIGN.md) · [Primary and secondary tests](outputs/decisions.tsv) ·
[Paired changes](outputs/changes.tsv) · [Uncertainty reports](outputs/reviews.tsv)

## Why this relative helps

A and C share a mother, B. D is C's father. The father of A is absent.
He might be D's brother, D's son or D's father. With one sampled allele
per person, all three histories predict the same [four-person sharing
patterns](../README.md#why-the-three-histories-are-difficult-to-separate)
at a single marker.

Suppose H is independently known to be D's mother. Under the three
histories, H is respectively A's grandmother, A's great-grandmother
or unrelated to A. At a single marker the chance that A and H
sample the same ancestral copy is 1/8 if the men are brothers, 1/16
if A's father is D's son and zero if A's father is D's father.

We added simulated calls from H to the original 160 families, including
32 ordinary full-sibling and 32 ordinary half-sibling controls. Both
views used the same 14 [candidate histories](outputs/models.tsv).
Knowing that H was a distinct parent excluded one of the original 15
histories because it already made A and C the two parents of D. The
same four people contributed the same calls at exactly the same
positions in each pair of fits. Only H's observations changed.

## Which histories could be distinguished?

Each fit retained all histories within two natural log likelihood units
of the highest score. A **correct sole history** means that only the
generating pedigree remained within this margin. A **stable preference**
requires the same single choice on all eligible markers,
on transversions alone and after each of 22 single-chromosome omissions
from each selection. These overlapping checks measure sensitivity.
They do not yield a probability that the choice is correct.

| Relationship of A's father to D | Four people, all markers | Five people, all markers | Five people, transversions | Five people, stable preference |
|---|---:|---:|---:|---:|
| Full brother | 0/32 | 32/32 | 30/32 | 21/32 |
| Son | 11/32 | 32/32 | 28/32 | 23/32 |
| Father | 1/32 | 32/32 | 30/32 | 29/32 |
| All related fathers | 12/96 | 96/96 | 88/96 | 73/96 |

The table counts correct sole histories or correct stable preferences
at 90% retention. The [primary criterion](DESIGN.md#outcomes-and-limits)
required the fit to single out brothers in at least 24 of the 32
families where that was true and in at most three of the 64 families
where the men were father and son. With H the all-marker fit passed
with 32 correct and zero false. None of the ordinary sibling controls
favored related fathers over the best simple history by more than two
units.

Among the 96 families with related fathers, the transversion fit
retained multiple histories in eight. In a further 15, both selections
agreed on a single history, but omitting a chromosome admitted an
alternative. Fourteen of those 15 changed
only on the transversion selection. One changed on both. Among the
64 ordinary sibling controls, the stricter review retained the correct
preference for all 32 full-sibling families and left all 32 half-sibling
families open. In one of the latter the all-marker comparison alone
favored a single wrong history.

## When calls are sparse

At 40% retention the consequences of the two rules diverged. Among
the same 96 families with related fathers, the five-person all-marker
fit retained a single correct history in 62, a single incorrect history
in two and several possibilities in 32. The transversion fit alone
gave 12 correct sole choices and four wrong ones. The combined review
reported three stable preferences, all correct. It classified 82
families as ambiguous, nine as sensitive to a chromosome omission and
two as having disjoint sets of histories across marker selections.

One error illustrates why the report records changes in the whole
retained set. In the first simulated family where A's father was D's
son (`son`, draw 0), both selections instead favored D's father. The
lead was 2.78 units on all markers and 3.51 units on transversions.
Omitting chromosome 14 from the all-marker fit left D's father first
but reduced the lead to 1.66 units. D's son came back within the margin.
The report names both alternatives for that omission and withholds
a combined preference.

No stable preference was wrong in these runs. This conservative rule
also withheld many correct first choices. Its performance depends on
the proposed histories, correct identification of H and shared simulation
and scoring assumptions about recombination, error and allele frequencies.
The two retention levels reuse the same genetic draws. Transversions
are a subset of simulated markers with the same error rate as other
markers. No ancient sample was fitted, and these results give no
estimate of how often a suitable fifth relative can be found.

## Inspect the evidence

* [Individual fits](outputs/fits.tsv) give the 14 scores, all leading
  histories, the retained set, the gap to second place and the combined
  review. `people` is four or five. Draws start at zero. Compare the
  same `truth`, `draw`, `mask` and `markers` across the two views.
* [Chromosome omissions](outputs/omissions.tsv) give the omitted
  chromosome, new leaders, new retained set and new gap whenever either
  set changes. [The reporting interface](../../../genetic_kinship/README.md#read-an-uncertain-comparison)
  also lists the tested chromosomes. A stable leader can still have
  close alternatives.
* [Counts by condition](outputs/summary.tsv) separate correct ranks,
  sole choices, errors and exclusion of the generating history.
  [Paired changes](outputs/changes.tsv) count gains or losses of a
  correct sole history. [Combined reviews](outputs/reviews.tsv) count
  each family once per retention level and view. The `different` column
  records differing leaders and can overlap the other categories.

## Reproduction

The [protocol](DESIGN.md) was registered at
`6cdc7915128fe33c341e2cbce030e2121e0da985`. The first runs used
`98920afcea56a263d1ed96a90750d344aa33771c`. After inspecting the sparse
error above, we added the details of changed omissions at
`74f05934d0c16c5c477d61b987cd0619dc1822e0`. The [source digests](outputs/inputs.tsv)
identify the files used to generate the final tables. The
[environment](outputs/environment.tsv) records the software versions,
seed and inheritance state counts.

From the repository root, verify both archives using only the Python
standard library.

```sh
python3 -B -S applications/complex_kinship/verify.py
python3 -B -S applications/complex_kinship/fifth_relative/verify.py
```

The [registered source files](../registered/README.md) include the
original Kinship package metadata. The archive check verifies that version
in a temporary directory. Fresh simulations record the current sources.

To reproduce the scores, use the [Genetic Kinship requirements](../../../genetic_kinship/README.md#installation)
and fresh output directories.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B verify.py
python3 -B -m unittest discover -s genetic_kinship/tests
cd applications/complex_kinship/fifth_relative
python3 -B test_fifth.py
trial=$(mktemp -d)
python3 -B simulate.py --out "$trial/first"
python3 -B simulate.py --out "$trial/reverse" --reverse
python3 -B -S verify.py --outputs "$trial/first" --replay "$trial/reverse"
```

The 640 paired comparisons returned 1,280 fits. The four-person view
reproduced the archived map digests and all 8,960 corresponding scores
within 0.00000001 natural log units. The detailed replay preserved the
original fit, model, count and decision tables byte for byte. All nine
[final table digests](checksums.sha256) matched across the two execution
orders. These runs took 13.41 and 13.45 seconds on one worker, including
compilation and simulation, with peak memory below 81 MiB. To compare
a rerun with the archive on the recorded installation, use
`python3 -B -S verify.py --replay "$trial/reverse"`.
