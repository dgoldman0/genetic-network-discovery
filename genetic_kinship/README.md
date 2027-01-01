# Genetic Kinship

Genetic Kinship compares possible inheritance histories using ordered autosomal
observations from three to six people. With three people on two parent–child
links, the two at the ends could be full siblings, half siblings, grandparent
and grandchild, or the parents of the middle person. A fourth relative may
help distinguish these alternatives. The path calculation shows how the
answers change as relatives enter the fit.

The package runs on its own. Its optional network command uses Genetic
Network Discovery to check a panel, evaluate roles and dates, and
compare a wider set of three-person histories. The separate
[local copy comparison](https://github.com/dgoldman0/genetic-network-discovery/blob/main/LOCI.md) uses two to four people. It accepts
a Discovery locus inventory or explicit chromosome windows.
All commands produce reports for review and leave networks and work
registers unchanged.

The [research workflow](https://github.com/dgoldman0/genetic-network-discovery/blob/main/RESEARCH_WORKFLOW.md) starts with an Adaptive
Kinship screen and follows a trio through Discovery into a joint fit.
It shows why the fit needs the original marker calls and how to interpret
a result when the two pairwise comparisons leave several histories tied.

## Installation

Use Python 3.10 or later on Linux with NumPy and `g++` (C++17). The
installer includes the C++ sources. Pedigree fits compile the required forward
calculation in temporary storage. From the repository root, install the
numerical package alone with

```sh
python3 -m pip install ./genetic_kinship
```

For the network commands in the [combined release](https://github.com/dgoldman0/genetic-network-discovery/blob/main/RELEASE.md), install
the two local packages together with

```sh
python3 -m pip install . './genetic_kinship[network]'
```

Installing the repository root alone installs only Discovery, which uses the
Python standard library. The commands below also work from the repository
root when the dependencies are present. The installed `genetic-kinship`
command is equivalent to `python3 -m genetic_kinship`. Check the installed
version with `genetic-kinship --version`.

## Try a family without a network

This synthetic example assumes a parent–child relationship between each
adjacent pair in A–B–C–D. The question is how A and C could be related.
The random calls demonstrate the interface only. Use a fresh directory.

```sh
python3 - <<'PY'
import numpy as np

people = list("ABCD")
np.savez("family.npz", release="synthetic", people=people, assays=people,
         marker_stage="unspaced", chrom=np.repeat([1, 2], 6),
         cm=np.tile([0., .02, .06, .08, .14, .20], 2),
         ones=np.full(12, 8), zeros=np.full(12, 9),
         tv=np.tile([False, True, True, True, True, False], 2),
         calls=np.random.default_rng(41).integers(0, 2, (12, 4)))
PY
OPENBLAS_NUM_THREADS=1 python3 -m genetic_kinship path --trio A B C \
  --path A B C D --observations family.npz --out family-fit
```

Read `family-fit/path_assessment.tsv` to compare the leading relationships
and close alternatives with and without D. For just three people omit
`--path` and supply three columns of calls. For four to six people give the
entire path in order, with the target trio consecutive in that same order.
The program fits every contiguous window containing the trio. The assumed
links have unknown directions. The operator is responsible for reviewing
identities, links and any exclusions before using this mode. Its summary
records that no network checks took place.

## Use a Discovery panel

Use the panel and optional family evidence for exactly one release. The
network command masks the external relationship between the first and
third people. Their DNA still contributes to the direct and joint fits.
The example below assumes files prepared for the four named people.

```sh
OPENBLAS_NUM_THREADS=1 python3 -m genetic_kinship network panel.jsonl \
  --evidence evidence.jsonl --trio A B C --path A B C D \
  --observations measured.npz --out network-fit
```

The ordinary trio report compares Discovery's 70 histories. Omit
`--path` to run only that report. The extra path comparison requires
a reviewed `parent_child` arm for every consecutive pair. An identity
hold on any pair blocks the path, including a hold between the masked
endpoints. Reserved people, mismatched releases and assay substitutions
also block the comparison. Check the roles, sex and date columns in
`models.tsv` alongside the genetic preferences in `assessment.tsv`.
The path diagnostic withholds directions, ages and sex. A preferred history
can contradict the records.

In a matched source checkout, add `--dates FILE` to `network` to apply
[reviewed calendar bounds](https://github.com/dgoldman0/genetic-network-discovery/blob/main/PEDIGREES.md#which-years-can-fit-together)
to the ordered or unordered trio. The summary records the digest of the
parsed rows. This choice can change which histories remain feasible and
which of them scores highest. It leaves the DNA likelihoods, observed roles,
identity holds and path diagnostic intact. An unknown birth year adds no
constraint. Omitting the file reproduces the original pedigree-only filter.

## When any of the three people could be in the middle

For a cluster without an established order, install the network extra and run

```sh
genetic-kinship network panel.jsonl --unordered --trio a b c \
    --observations trio.npz --out trio-review
```

List the people in observation column order. The equivalent Python call
`fit_unordered_trio(data, people)` returns the joint scores and marker audit
without checking network records. The original `fit_trio` and the ordered
network command keep their endpoint and arm comparisons. Those views
change the observations when the middle person changes, so only the joint
view supports a common ranking across all three choices.

The three orders of the 70 standard templates give 152 distinct directed
pedigrees. In `scores.tsv`, the prefix of each model names the permutation
of the alphabetically sorted identifiers. The columns `a`, `b` and `c`
give the actual people in template order. Only the 123 rows with
`centered=1` designate a middle person in column `b`. The other 29 trees
occur in all three orders. Each appears once with its ordered names in
`aliases`. Equal scores can still represent distinct family histories.
Loss is relative to the best of all 152 histories on that marker set.

The command checks holds, birth dates, recorded sex and parent–child
roles across all three pairs, including any supplied via `--evidence`.
It writes constraints in `models.tsv` and separate genetic and feasible
winners in `assessment.tsv`. An empty list indicates missing observations
or no eligible history. Use `summary.tsv` to distinguish the two.
This comparison supports review only. It cannot take an ordered `--path`.

## Prepare observations

Supply a NumPy archive loadable with `allow_pickle=False`. Each marker
has one row in each observation array. The study supplying it checks allele orientation,
quality, identity, duplicate positions, reference membership and the choice
of evaluation chromosomes. Keep screening chromosomes out of the input
when a protocol reserves them for selecting relatives.

| Field | Value |
|---|---|
| `release` | Nonempty source identifier, equal to the canonical panel digest for the network command |
| `people`, `assays` | Ordered arrays of strings, one entry per column of calls |
| `marker_stage` | Scalar string `unspaced` |
| `chrom`, `cm` | Integer autosomes 1–22 in order, with finite nondecreasing genetic positions in centimorgans within chromosome |
| `bp` | Optional positive integer positions, strictly increasing within each chromosome |
| `ones`, `zeros` | Integer allele counts in a reference excluding the tested families |
| `calls` | Integer matrix with one sampled allele per person per marker, 0 or 1, and 2 for missing |
| `tv` | Boolean transversion indicator |

The selector requires two observed people, 14 outside calls and at least
two of each outside allele. It spaces all eligible sites and eligible
transversions independently at 0.05 centimorgans. Rebuild previously
spaced inputs to recover omitted sites. For compatibility the network
command warns on a missing stage and records it as `unspecified`. Neither
command can restore observations absent from the supplied file.

### Check reference coverage before selecting markers

The experimental [reference census](https://github.com/dgoldman0/genetic-network-discovery/blob/main/applications/atlas/README.md)
asks how often a frequency cutoff removes a marker where the reference
sample contains both alleles. To check another reference sample, first
exclude the families under study. Supply one row per outside profile and
one column per marker. **This helper takes dosages** of 0, 1 or 2 copies
of the first allele, with 3 for missing. The `calls` array above uses a
different encoding and orientation.

```python
from genetic_kinship.reference import reference_counts

counts = reference_counts([[0, 3], [1, 2], [0, 2]])
assert counts.observed.tolist() == [3, 2]
assert counts.first.tolist() == [0.5, 2.0]
assert counts.minor_profiles.tolist() == [1, 0]
```

Each observed profile contributes one draw. At the first marker, one
heterozygote contributes half a draw to each allele. At the second, both
observed profiles carry only the first allele. `counts.smoothed` adds
half a draw to each allele, so use `counts.minor` to check whether the
rarer allele was observed at all. Keep these fractional counts separate
from the integer inputs to the pedigree commands.

### Reconstruct a parent's two copies

The experimental [parental reconstruction interface](https://github.com/dgoldman0/genetic-network-discovery/blob/main/genetic_kinship/RECONSTRUCTION.md)
uses these counts, the parent and two contributors to predict an allele
where the parent has a gap. A child's calls on either side help estimate
which copy the child inherited. The default retains the pilot's frequency
filter. The optional model uses the uncertainty in each reference count to
make predictions at rarer markers. This NumPy interface requires no
compiler or network panel.

## Read the results

* `summary.tsv` binds the input file digest to the target and the mode.
  `path_markers.tsv` records the map sizes, overlap, score margins and
  SHA-256 digests of the selected zero-based rows encoded as little-endian
  signed 64-bit integers. Each map stays fixed across windows.
* `path_assessment.tsv` uses the best history for each relationship.
  The codes `full`, `half`, `grand` and `parents` identify full siblings,
  half siblings, grandparent and grandchild, and parents of a common child.
  Ties use 0.00001 natural log units. Alternatives within two units of
  the best score remain visible. A person with no usable observations
  in a window yields `insufficient_data`.
* `path_histories.tsv` reports each history, its loss from the best fit
  and scores by chromosome. `left` is the zero-based position of the
  first of `n` people in the window. Within that window `0>1` means the
  first person is a parent of the second. Indices at or above `n` denote
  unsampled parents. Chromosomes without informative sites have value `NA`.
* The network command also reports the two arms, masked candidate and
  model constraints. In `scores.tsv`, `direct` uses the endpoints only,
  `arms` assigns each position to at most one arm and `joint` uses all
  three observations together. This trio selects its own positions with
  the same outside reference, so its counts can differ from the path
  diagnostic. `assessment.tsv` reports unconstrained and feasible winners.

Each score is a natural log likelihood ratio relative to unrelated
founders. The model integrates founder allele frequencies and missing
calls, assumes a symmetric 0.5% observation error and resets inheritance
at each chromosome. The two maps and nested windows reuse observations.
Never sum their scores. The margin has no calibrated probability attached.
Simple paths omit additional relationships among founders. Population
structure, linked markers and a missing family structure can all affect
the ranking. A first choice alone cannot confirm a relationship.

## Compare local chromosome copies

`genetic-kinship copies` accepts marker arrays with physical positions.
Use `--locus INVENTORY ID` for a Discovery interval or repeat
`--window CHROM LO_CM HI_CM` for adjacent windows. The
[worked example](https://github.com/dgoldman0/genetic-network-discovery/blob/main/LOCI.md#try-the-two-commands-together) checks
all six pairs and all four triples, then compares 45 assignments
conditional on a recorded parent and child. The array interface
`compare_copies(data, [(chrom, lo, hi)], parent_child=True, split_bp=position)`
works without Discovery and assumes that column order. It returns
tables of log scores, quarter omissions and results on each side
of the optional split. The study supplies the reference counts,
identity checks and pedigree assumptions when using the array interface.

With a recorded parent and child first, `--check-order` adds a comparison
of the two possible orders of the other people. The existing family
model allows the fourth person to share the child's other copy. The
third person has a different role. The sign of the common-copy
advantage can depend on which person takes each role.

## Review a change of partner

Use `genetic-kinship breakpoints` with Discovery to compare a direct
switch with a gap, an overlap, or continued sharing. The
[breakpoint guide](https://github.com/dgoldman0/genetic-network-discovery/blob/main/BREAKPOINTS.md) covers observation files,
participant and marker checks, and a worked example. The array calls
`review_breakpoints(data, window)` and `review_carriers(data, core)`
also run with Kinship alone. Both take an autosome and half-open
genetic bounds as a triple. The second assumes a shared core and
examines subsets on either side. Neither assigns a crossover or an age.

## Python interface and tests

`fit_path(data, start=0)` accepts the observation arrays described under
Prepare observations in a dictionary and the zero-based start of the target
trio. It returns a mapping from
table names to pairs of rows and optional column names. `fit_trio(data)`
takes exactly three columns, assumes the same two parent–child links and
returns score rows and a marker audit. Pass a sequence of immutable,
uniquely named trio histories as `models` to use other hypotheses. Each history
provides `name` and a `parents()` mapping in parent-before-child order
with roles A, B and C for the observed people. Both functions rely on
the caller for identity and evidence checks.

For example, to compare the path calculation and the three-person fit on
the synthetic `family.npz` archive created earlier, run the following in Python.

```python
import numpy as np
from genetic_kinship import fit_path, fit_trio

with np.load("family.npz", allow_pickle=False) as source:
    data = {k: source[k] for k in ("chrom", "cm", "ones", "zeros", "calls", "tv")}
tables = fit_path(data)
assessments, _ = tables["path_assessment"]
scores, audit = fit_trio(dict(data, calls=data["calls"][:, :3]))
```

### Explicit pedigrees in Python

The experimental `Comparison` class scores histories you specify. Give each
person one identifier across all their appearances in a pedigree. Each
link names a parent followed by a child. A missing parent contributes an
independent founder copy. In this example B has children A and C. The two
fathers U and D could be unrelated or could share both parents G and H.
Only A, B, C and D have observations. Continue with the synthetic `data`
dictionary above.

```python
from genetic_kinship.experimental import Comparison, Pedigree
from genetic_kinship.reporting import assess

people = tuple("ABCD")
links = (("B", "A"), ("B", "C"), ("U", "A"), ("D", "C"))
shared = (("G", "U"), ("H", "U"), ("G", "D"), ("H", "D"))
comparison = Comparison(people, [
    Pedigree("unrelated_fathers", links),
    Pedigree("brothers", links + shared),
])
fits, audit = comparison.fit(dict(data, people=people, marker_stage="unspaced"))
report = assess(fits)
print(report.status, report.preference, report.decision)
for view in (report.all, report.tv):
    print(view.status, view.leaders, view.retained, view.gap)
    for change in view.changes:
        print(change.chromosome, change.leaders, change.retained, change.gap)
```

Supply the people in call-column order. Each history uses one joint
likelihood across the people, even for a shared grandparent. The two
selections `all` and `tv` reuse calls. Inspect each separately. Each fit
reports its leading histories in `top`, alternatives within two natural
log units of the best in `retained` and observed chromosomes in
`chromosomes`. Use `scores(omit=1)` to omit chromosome 1 when present.
If any person lacks eligible calls, that selection returns
`insufficient_data` and no scores.

The comparison accepts three to six observed people, at most 32 people
per pedigree including unsampled ancestors, 128 histories and 4,096
inheritance states summed over histories. It checks ancestry and
observation order. The caller chooses hypotheses and checks identities,
roles and dates. The [synthetic pilot](https://github.com/dgoldman0/genetic-network-discovery/blob/main/applications/complex_kinship/README.md)
illustrates how several histories can remain plausible. This interface
is separate from both commands.

### Read an uncertain comparison

Pass both fits from the same comparison to `assess`. The example above
returns `ambiguous`. Both selections rank the unrelated fathers first
and keep the brothers within the review margin. The combined
`preference` is `None`. Each selection reports the leaders within
0.00001 natural log units, all candidates within two units of the best,
and the gap from first to second. With fewer than two scores the gap
is `None`. A tie, close alternatives and a single retained candidate
have separate labels. The individual scores remain available through
`fits["all"].scores()` and `fits["tv"].scores()`.

| Combined status | Interpretation |
|---|---|
| `insufficient_data` | A selection lacks scores. Inspect the other selection separately. |
| `one_candidate` | Only one history was supplied. |
| `marker_disagreement` | The two sets within the margin have no history in common. |
| `ambiguous` | The sets overlap and at least one retains several histories. |
| `sensitivity_unavailable` | A selection covers only one observed chromosome. |
| `chromosome_sensitive` | Both selections favor the same single history, but dropping a chromosome changes that result. |
| `stable_preference` | Only one history remains in both selections, and it stays the sole choice after every tested omission. |

Only the last status names a preference. Each selection lists the
chromosomes tested in `tested` and the omissions that change its leaders
or retained histories in `changed_leaders` and `changed_retained`.
Each entry in `changes` gives the omitted chromosome, the new leaders,
the retained histories and the new gap. A competing history can enter
the margin while the first choice stays the same. The combined report's
`different_leaders` flag records a ranking change between marker selections
even when the retained sets overlap. Omissions subtract the chromosome's
score contributions.

The two selections overlap, and agreement cannot establish a probability
that a history is true. All outcomes stay `review_only`. The
[fifth-relative experiment](https://github.com/dgoldman0/genetic-network-discovery/blob/main/applications/complex_kinship/fifth_relative/README.md)
measures the consequences of this rule on simulated families.

### Local phase review (experimental)

For a supplied autosomal interval where one or two participants carry phased
diploid haplotypes alongside unphased diploid or single-allele relatives
(layouts `PDS`, `PSS`, `PDDS`, or `PPS`), the standalone subpackage
`genetic_kinship.phase_review` compares five local inheritance and orientation
hypotheses: continuous common-copy sharing, a phase switch, a genuine sharing
boundary, a combined boundary and phase switch, or background/subgroup sharing.
It runs with Python 3.10+ and NumPy alone—no C++ compiler, Discovery
installation, or study checkout is required—and leaves all existing
`genetic_kinship` commands and exports unchanged.

Call `review_phase(data, layout, window)` with typed observation wrappers
(`PhasedDiploid`, `UnphasedDiploid`, and `SingleAllele`, using `-1` for missing
observations and rejecting legacy single-allele code `2` and half-missing
phased pairs). The default `PhaseReviewConfig()` is explicitly uncalibrated
(`calibrated=False`), runs on unthinned primary markers (`tau=1.0`, `error=0.01`,
equal five-class priors), reports pooled, transition-only, and transversion-only
views alongside thinning and error sensitivity sweeps, and keeps event support,
shared side, event ordering, cutpoint locations (`model_estimate`), and focal
copy orientation strictly separate. When external phase-block metadata is
supplied, continuity is checked across every phased column before joint
filtering; when omitted, `phase_blocks_verified` is `False`. Use
`study40_replay_config(layout)` to opt into frozen Study 40 parameters, and
pass `holdout_mask` to review withheld heterozygous focal sites without
refitting partner observations. All outputs stay review-only; nominal 90%
cutpoint intervals showed 75.9–89.9% empirical coverage under linkage in the
[v0 phase review specification](https://github.com/dgoldman0/genetic-network-discovery/blob/main/genetic_kinship/PHASE_REVIEW_PLAN.md).

Focal-carrier selection and window width should match phasing quality.
Modern high-coverage or partner-blinded phased arrays usually maintain at
most one switch across `5–10 cM`, matching the single-switch assumption of
`sumprod`. Whenever a modern phased carrier exists for a historical locus,
place it in `P0` (`PDS`, `PPS`, or `PDDS`), phasing each modern carrier
without its locus partners and masking originally missing array sites.
Supply ancient genomes strictly as raw single-allele calls (`SingleAllele`,
`S`) so ancient imputation and switch errors stay out of the evaluation.
Reserve GLIMPSE2-imputed ancient `P0` layouts for ancient-only loci or
four-way ancient-anchored checks: ancient imputed genomes often carry
several natural switches per `10 cM`, where single-switch `sumprod` can
absorb extra switches into a spurious boundary and unlocalized switches can
keep `bin_col0` below `allele_min_orientation` on held-out heterozygotes.
When `multi_switch_mimic` fires, inspect unconstrained `fhmm` per-bin tracks
alongside narrower windows (such as `2–6 cM`), and decompose any four-way
`background_subgroup` call into three-person sub-trios to separate
opposite-homolog bridges from absent sharing.

### Tests

The independent gene-drop simulators are `model.simulate` for trios and
`pathmodel.simulate` for simple paths. From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m unittest discover -s genetic_kinship/tests
```

These checks use synthetic observations. The public Mödling measurements
and calibration remain in [the originating study](https://github.com/dgoldman0/adna-cross-site-kinship/tree/cb9f3eeb30a7cbbe24beda6885eba7b9278627b7/18_joint_families/transversions/validation).
