# How many children could rare alleles bring into the comparison?

**Seventeen more children could meet the coverage requirements**, bringing
the total from 49 to 66 of the 83 children in the
[Genetic Pattern Atlas pilot](https://github.com/dgoldman0/genetic-pattern-atlas/blob/3b9150fb952dc875418104d23d70d556b542ad3f/reconstruction/README.md).
This count includes markers where only one person in the reference sample
carried the rarer allele. Requiring two such people drops the total to 62.
We used only the presence or absence of a call in each family. How well
these markers predict a child's recorded allele remains open.

## Where the coverage comes from

The pilot hid the middle eight centimorgans of each child's region. We
counted 8,469 observations there where the parent had a gap and at least
one of two other people had a call. The original frequency rule retained
3,439. Among the [5,030 exclusions](outputs/bands.tsv), the reference
sample showed only one allele at the markers for 2,961 observations.
For the other **2,069 observations**, the rarer allele accounted for
less than 1% of reference draws at 1,054 observations and from 1% to
under 5% at 1,015. A marker can contribute to several children's counts.

Each [coverage comparison](outputs/coverage.tsv) keeps the original
markers and applies the indicated addition to the center and both flanks.
A child needs 20 observations in each of the three parts.

| Additional markers | Eligible children | Connected groups | Children outside the Carpathian migration cohort |
|---|---:|---:|---:|
| None (pilot) | 49 | 11 | 8 |
| Observed minor fraction from 1% to under 5% | 58 | 12 | 9 |
| Minor allele in at least two reference profiles | 62 | 13 | 9 |
| Both alleles observed in the reference | 66 | 14 | 10 |
| All markers with at least ten reference calls, including uniform samples | 75 | 17 | 11 |

The pilot required 60 children in 12 connected groups, including ten
children outside the largest cohort. Including all variable markers
reaches that last minimum exactly. One child outside the largest cohort
goes from 13 central observations to 21. Four of the eight additions
depend on a minor allele observed in just one reference profile. Losing
those four observations leaves that child below the minimum.

Fourteen of the 17 newly eligible children belong to groups represented
in the original evaluation. The remaining three add three groups.
Together these 17 children supply 454 central observations, including 197
at newly admitted markers. A follow-up can compare predictions on these
children separately and account for dependence within groups.

## Where the 2% correction breaks down

The [pilot calculation](https://github.com/dgoldman0/genetic-pattern-atlas/blob/3ec19a14baeee7f9e6a19f270c3a3574e3b7e329/reconstruction/copies.py)
assumes a 2% symmetric observation error. It converts a smoothed observed
frequency `f` to a founder frequency `(f − 0.02) / 0.96`. After the
coverage census, we checked the range of this expression. **1,404 of
the 2,069** additional observations at variable markers would yield a
frequency outside [0, 1]. Admitting only the 665 within range would
leave 58 eligible children. A model that uses the full set needs to
account for uncertainty in the frequency and the observation process.
The census supplies no estimate of the resulting prediction accuracy.

For the [reference checks](outputs/reference.tsv) we counted each marker
once per cohort, giving 6,734 cohort and marker combinations. The mean
rate of disagreement between reference profiles from the same burial
site was 1.2% to 5.8% lower across cohorts than the rate between sites.
The [design](DESIGN.md) explains the weighting and possible sources of
this difference. When all remaining calls agreed after withholding one
reference profile, the withheld draw disagreed in 437 of 1,237,051
comparisons (0.035%). These comparisons reuse profiles and condition on
agreement. Genuine variation also contributes to disagreement, so this
rate cannot replace the assumed observation error.

## Which inputs apply to a new comparison?

The census above reproduces the original reference pools. A later
[Atlas identity audit](https://github.com/dgoldman0/genetic-pattern-atlas/blob/12576c797810df9a398e26dd48ea021ba090fddf/reconstruction/IDENTITY.md)
found two people under review in the Carpathian migration pool.
Excluding them reduces that pool from 977 to 975 people. The effect
on the 66-child coverage estimate remains untested. For a new comparison,
[screen the registry](../../IDENTITY.md) before counting reference calls
and use the same screened pool for the [pilot and extended models](../../genetic_kinship/RECONSTRUCTION.md).

## Reproduce the census

The [program](census.py) uses the Genetic Kinship
[reference counts](../../genetic_kinship/reference.py). It checks the
Atlas reader and [availability archive](https://github.com/dgoldman0/genetic-pattern-atlas/blob/3ec19a14baeee7f9e6a19f270c3a3574e3b7e329/reconstruction/evidence/archives.tsv)
by SHA-256. The pinned reader verifies the plan and the three files in
the [Study 63 public bundle](https://github.com/dgoldman0/adna-cross-site-kinship/blob/5fd37651af0f31e6a72d08db3818f42a8eefda2a/63_karasuk3_consensus_snowball/asparn_schletz/outputs/inputs.tsv)
from the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW)
on the GRCh37 map. Use the [Atlas reproduction guide](https://github.com/dgoldman0/genetic-pattern-atlas/blob/3b9150fb952dc875418104d23d70d556b542ad3f/reconstruction/REPRODUCE.md)
to locate the archived inputs and regenerate the nomination plan.

From the toolkit root, set `ATLAS` to the Atlas checkout at
`3ec19a14baeee7f9e6a19f270c3a3574e3b7e329`, `PLAN` to its regenerated
`plan.json`, `AVAILABILITY` to the pilot's `availability.tsv.gz` and
`PANEL` to the `target_32panel_dated` directory. Set `WORK` to a fresh
output location. The census needs no historical losses or predictions.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -B -W error -m unittest applications.atlas.test_census genetic_kinship.tests.test_reference
for batch in 1024 317
do
    python3 -B -W error -m applications.atlas.census --atlas "$ATLAS" \
        --plan "$PLAN" --availability "$AVAILABILITY" --panel "$PANEL" \
        --batch "$batch" --out "$WORK/$batch"
    diff -qr applications/atlas/outputs "$WORK/$batch"
done
```

The [case table](outputs/cases.tsv) contains anonymous counts for each
part of the window. In this table and the frequency totals, `repeated`
and `in_range` are overlapping subsets of the newly admitted variable
markers. The final two runs took 6.1 and 4.3 seconds on one CPU thread
with Python 3.11.18 and NumPy 2.4.6. Both reproduced every field of the
archived coverage records for all 83 children and returned identical
tables at the two batch sizes.
