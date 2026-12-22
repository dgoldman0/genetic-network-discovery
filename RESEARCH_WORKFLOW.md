# Research workflow

Two pairs, A–B and B–C, show strong DNA sharing. What does that tell us
about A and C? They could be siblings, or one might be the other's
grandparent. They could also be two unrelated people who had a child
together. Each possibility can produce two strong comparisons through B.

## Choose where to start

| Research question | Package | What to carry forward |
|---|---|---|
| Which pairs share more DNA than expected in this population? | [Adaptive Kinship](adaptive_kinship/README.md) | Pair scores, quality flags, candidate intervals, stability and matched comparisons for review |
| Which connection merits a closer look? | [Genetic Network Discovery](PEDIGREES.md) | A candidate pair or group, the evidence on each connection and any constraints on a family history |
| Where do several pairs overlap, and could they share one chromosome copy? | [Discovery and Genetic Kinship](LOCI.md) | A locus ID, the supporting intervals and separate local comparisons on two marker classes |
| Which inheritance histories fit these people together? | [Genetic Kinship](genetic_kinship/README.md) | Competing models, score differences and sensitivity to the markers and people included |

Start with Adaptive Kinship when you have a prepared genotype panel.
With a reviewed network you can start directly in Discovery. If a study
already has a specific family hypothesis and marker observations, Genetic
Kinship can also [fit an assumed path independently](genetic_kinship/README.md#try-a-family-without-a-network).

Both kinship packages examine autosomal inheritance. Adaptive Kinship
can simulate [pairwise pedigrees](adaptive_kinship/pedigree_model.py).
Genetic Kinship asks how the observations from several people fit **one
family history**. The study supplies the identity review and original
marker observations between stages.

Starting from a chromosome position is also possible. The
[locus example](LOCI.md#try-the-two-commands-together) follows a
candidate interval into a four-person comparison. It shows how the
preferred assignment can change across a gap. The example below
starts with people and compares whole family histories.

## Run the example

The [example program](examples/research_workflow.py) generates A, B, C and
32 outside references once. It runs the three packages, prepares the files
that a study would supply and checks the results described below. Use
Linux, Python 3.10 or later, `gcc` and a C++17 compiler named `g++`.
From the repository root in a fresh Python environment, run

```sh
python3 -m pip install . ./adaptive_kinship ./genetic_kinship
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B examples/research_workflow.py work/trio
```

Use a new output directory each time. All file names below are relative
to `work/trio/`. The example uses synthetic data and requires no downloads
after installation. It creates no work register. The study decisions in
the program apply only to this example.

## 1. Screen pairs and review the evidence

The example supplies a roster, packed genotypes and a marker map in
[Adaptive Kinship's input format](adaptive_kinship/README.md#prepare-the-panel).
All 35 people contribute to the screen. Each person has one observed
allele at each of 11,264 sites on 22 autosomes.

| Output | What to inspect | Result here |
|---|---|---|
| `screen/summary.tsv` and `screen/screen.tsv` | Eligible comparisons, identity flags and calls | 595 pairs scored. A–B and B–C reached the segment check. |
| `stability/pairs.tsv` | Recurrence of the same 12-centimorgan window across marker selections | Both pairs received 20 of 20 priority votes. |
| `background/pairs.tsv` | Number of matched peers and how many equalled or exceeded the focal result | Both pairs had 16 peers and zero exceedances. Both have `support=limited` and `automatic=0`. |

The 20 votes test sensitivity to marker selection. The matched comparisons
ask how unusual the signal is among similar pairs. Ranking the focal pair
alongside its 16 peers gives a best possible fraction of 1/17, or 5.9%.
Even first place falls short of the 5% cutoff for automatic selection.

For real observations, check sample identity, repeated assays, coverage,
damage, population structure and the study's positive controls. Examine
the separate transversion results and inspect the matched references.
Record the reason for retaining or withholding each comparison.

## 2. Supply reviewed evidence to Discovery

The example's `review()` function creates a [Discovery panel](FORMAT.md#input-panel)
in `panel.jsonl` with the three people under study. Its separate
`evidence.jsonl` contains two [arm records](PEDIGREES.md#the-optional-file).
An arm is one comparison on the path through B. Each record carries the
panel's canonical digest, the two identifiers, the source table's digest
and the marker count used for the baseline all-marker check. Parental
direction, detection probability and the shared copy remain unknown.

| Evidence available after review | How the study can represent it |
|---|---|
| Unresolved identity or duplicate concern | Use `hold` for the affected pair and resolve the identity before fitting. |
| Qualified genome-wide signal with absent or unstable segment support | Retain a `lead` for follow-up. |
| Additional segment support from screening, as in this example | Use `screen_segment`. Keep the interval and its diagnostic results in the study. |
| Documented family relationship | Use `recorded`, or `parent_child` when specifically established. Supply a direction only when supported. |

These annotations enable pedigree searches. Adding a measured link
requires [independent segment evidence](FORMAT.md#returning-an-independent-measurement).
A marker vote fraction cannot serve as a detection probability. When
the panel changes, reconcile the identities and assays and reissue the
reviewed evidence against the new digest.

The example runs `genetic-network-pedigrees` with `--via '*'` to find
pairs with a shared contact. In `search/candidates.tsv`, the only row
is A–B–C. Both arms have evidence (`known=2`), and neither has a measured
link (`measured=0`). A–C was screened in the original panel and has no
retained arm. The action `check_AB_BC` keeps both measurements open.
The study can explore family models now while those checks remain due.
The search summary reports `feasible=0` because `--via` only finds
candidates. The trio fit in the next step evaluates the histories.

To repeat just this search from the example's output directory, use

```sh
genetic-network-pedigrees panel.jsonl --evidence evidence.jsonl \
    --via '*' --out search-again
```

## 3. Compare the three people together

The example passes the candidate order from the search to `fit()`, which
uses the original calls to prepare [ordered observations](genetic_kinship/README.md#prepare-observations)
in `observations.npz`. The panel digest, identifiers and assays must agree.
Only the 32 outside references contribute to the allele counts. The
program supplies the unspaced markers so Genetic Kinship can select
the full and transversion maps separately. Pair scores and interval
summaries alone cannot reconstruct these observations.

The `genetic-kinship network` command compares 70 histories for
`--trio A B C`. It masks any external A–C relationship label while
retaining their DNA. No birth ranges or parental roles constrain this
example. The common mean year is a synthetic placeholder.

To repeat only this fit from the example's output directory, use

```sh
genetic-kinship network panel.jsonl --evidence evidence.jsonl \
    --trio A B C --observations observations.npz --out fit-again
```

Read `fit/assessment.tsv` by row. Each row uses a different view of the
same family observations.

| View | DNA used | What happened |
|---|---|---|
| `direct` | A and C alone | The leading histories differed between marker sets. The all-marker lead over unrelated founders was just 0.061 natural log units. |
| `arms` | Each site contributes to at most one of A–B and B–C | Five histories tied for first on both maps. They imply different relationships between A and C. |
| `joint` | All three people together | Both maps ranked `separate_1_1` first. In this model A and C are unrelated founders and both are parents of B. |

The five tied histories put A and C in four kinds of relationship.
They could be full siblings, half siblings, grandparent and grandchild
in either direction, or B's two parents. Each fits the two comparisons
with B equally well. The joint calculation can distinguish them because
it also tests how A's and C's alleles occur together with B's at the
same sites.

The joint fit recovered the family used to generate the calls. At each
independent site the generator sampled two alleles for each parent. B
inherited one from each, and the program recorded one randomly chosen
allele per person. The search received no parent–child labels. This
example tests the workflow under simplified conditions. It cannot
establish accuracy on ancient samples.

## 4. Decide what the result supports

Check `fit/scores.tsv` for close alternatives and `fit/models.tsv` for
role, sex and date constraints. Here `consistent_rank_only` means the
same history ranks first on both maps. The next joint history,
`separate_1_2`, places A one generation and C two generations above B
on different sides. It trails by 15.11 natural log units on all markers
and 10.73 on transversions. These margins have no calibrated probability
attached. The maps reuse observations, as do the screen and the joint
fit. Keep the scores separate. Agreement
provides a reason to investigate the model and leaves the decision
at `review_only`.

* **Marker sets disagree or histories tie.** Keep the competing
  histories visible. Check coverage, damage and sensitivity to the
  reference population or an influential chromosome.
* **The genetic preference conflicts with dates or recorded roles.**
  Compare unconstrained and feasible rankings. Check identity and the
  [source of the dates](PEDIGREES.md#which-years-can-fit-together)
  before interpreting the conflict.
* **A fourth relative could distinguish the alternatives.** The
  [network path fit](genetic_kinship/README.md#use-a-discovery-panel)
  accepts four to six people when every consecutive pair has a reviewed
  `parent_child` record. The screening evidence here leaves that
  requirement open.

Preserve the pair evidence, unresolved checks and competing histories
in the study record. The example leaves the network panel unchanged.
