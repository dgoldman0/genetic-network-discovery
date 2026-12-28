# How much coverage could rare alleles add?

The [parental reconstruction pilot](https://github.com/dgoldman0/genetic-pattern-atlas/tree/3ec19a14baeee7f9e6a19f270c3a3574e3b7e329/reconstruction)
lost 5,030 of 8,469 covered observations at its frequency screen. How
many show both alleles in the reference sample, and how many additional
children could meet the original coverage requirements using those
markers? This census measures eligibility only. The pilot counts and
per-child coverage are already known.

## What to count

Use the original 83 cases, 24-centimorgan windows, transversions, map
exclusions and primary reference pools. Exclude all 659 people in the
original exclusion list. For each family use just the presence or absence
of a call. In the central eight centimorgans count each child observation
missing in the parent and covered by either contributor. On each flank
require a child observation and at least one of the three other people.
Count a repeated marker once per child here. Check each case against the
archived availability table before interpreting any change.

For each marker let n count observed reference profiles and k sum their
first-allele dosages divided by two. The pilot requires n ≥ 10 and
0.05 ≤ (k + 0.5)/(n + 1) ≤ 0.95. Keep that definition for the baseline.
Among frequency exclusions, distinguish a single observed allele from
two alleles with an observed minor fraction below 1% or from 1% to below
5%. Use min(k, n − k)/n for these subdivisions because smoothing gives
positive weight to an unobserved allele. Keep low counts separate.

Compare coverage under the original rule, adding the 1% to under 5%
group, adding all excluded markers with both alleles observed, and
allowing every marker with n ≥ 10 as an upper bound. Also check how
much coverage remains if a newly included minor allele must occur
in at least two reference profiles. Apply each rule to the center and
both flanks. Require 20 observations in **each** part. Count children,
connected groups, children outside the largest cohort and the overlap of
newly eligible cases with previously evaluated groups. The pilot needed
60 children, 12 groups and 10 children outside the Carpathian migration
cohort. These counts address only the sample size requirements.

## Reference checks

Use each covered central marker once per cohort, before the frequency
screen. Compare mean disagreement between two distinct reference profiles
from the same recorded country and site with disagreement across sites.
Average each rate equally across markers with at least ten calls and both
kinds of pairs. Report one minus the ratio of the two means. This measures
clustering by site, which could include relatives and differences in
sample preparation as well as local population structure.

Withhold each observed reference profile in turn. When at least ten
remaining profiles all show the same allele, count disagreement with
the withheld draw, giving a heterozygote half weight. This measures the
risk of predicting from apparent uniformity. Genuine rare variation
also contributes, so the comparison alone cannot identify the technical
error rate.

Repeat with a different marker batch size and compare all tables. Stop
before fitting any model, choosing a new cutoff or scoring child alleles.
