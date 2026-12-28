# Where does support for a shared chromosome copy change?

Suppose one person matches a first partner on the left of an interval
and a second partner on the right. Is there an abrupt change, a gap,
an overlap, or evidence for one match throughout? The network supplies
the reported intervals. The original marker observations let us compare
these explanations. A second analysis follows the people who may still
share a copy as we move away from a proposed common stretch.

All reports are optional and read-only. Each writes a fresh directory.
They leave network links, relationship classifications, screening
thresholds, proposals and the measurement register unchanged.

## Try the two analyses

Install Discovery 0.8.2 or later and Genetic Kinship 0.2.3 or later from the source root.
The example creates four synthetic people and their observed alleles.
It runs both commands and checks the output.

```sh
python3 -m pip install . ./genetic_kinship
OPENBLAS_NUM_THREADS=1 python3 -B examples/breakpoint_review.py work/demo
```

In `work/demo/inventory/junctions.tsv`, two people match the same left
and right partners. The screened intervals overlap from 20 to 28
centimorgans (cM). In `change/review.tsv` under the same example folder,
the first comparison favors both partners matching the same copy across
part of the interval. In `core/carriers.tsv`, columns 1, 2 and 4 have the
strongest support on the left and columns 1, 3 and 4 on the right.
The final 4 cM on the right have no observations. All eight bins there
remain unresolved.

## Find candidates throughout a network

```sh
panel=applications/jewish/update/outputs/panel.jsonl
genetic-network-loci "$panel" --junctions 2 --out work/inventory
```

Each arm must reach the panel's existing minimum length. On one source
map and chromosome, the first arm must start and end before the second
in both physical and genetic coordinates. Each must connect the focal
person to a different partner. Nested intervals and conflicting physical
and genetic orders are excluded. A shared interval between the partners
is optional. Screening candidates and measured links stay separate.

The number after `--junctions` sets the maximum uncovered distance in cM.
Zero retains overlaps and touching genetic endpoints. There is no limit
on overlap width. The option adds two tables to the
[ordinary inventory](LOCI.md).

* `junctions.tsv` preserves both full intervals, references, the focal
  person, partners, family blocks, sites and calendar separation. A
  negative `gap_cm` measures overlap. `first_bp` and `last_bp` bound
  the region between the two inner endpoints. This is interval geometry.
* `recurrences.tsv` pairs two different focal people with the same
  ordered partners when those regions intersect in both base pairs and
  cM. Each row gives the intersection and both junction IDs. A shared
  partner or family can produce many rows. Counts do not measure
  independent inheritance events.

The [usual input options](LOCI.md#supply-the-evidence-and-family-constraints)
apply, including `--state`, `--evidence`, `--blocks`, `--hide` and
`--screens`. Supply the matching evidence to enforce identity holds
and family relationships. Hidden or held comparisons exclude a candidate
even between the two partners. Use `--independent` to require distinct
family blocks among all three people, or all four for a recurrence.
Distinct recorded blocks alone cannot establish independence.

With `--region CHROM FIRST_BP LAST_BP`, the inner region must touch the
requested range. A gap can meet this test even if neither arm touches
the range. Both witnesses remain in the junction table. The ordinary
interval index retains its original filtering. For a dense network,
`--max-size 2` skips larger all-pairs intersections without disabling
the junction search.

## Compare partner changes on the markers

The [observation file](LOCI.md#review-original-marker-observations)
uses the same unspaced NumPy arrays as `genetic-kinship copies`.
Supply physical bases, genetic positions, outside allele counts, marker
classes and one allele per person or the missing value 2. The panel
alone contains no such observations. The example can be reviewed again
with the installed commands.

```sh
d=work/demo
id=$(awk -F '\t' '$5 == "center" {print $1}' "$d/inventory/junctions.tsv")
genetic-kinship breakpoints "$d/panel.jsonl" --people center left right peer \
    --observations "$d/calls.npz" --junction "$d/inventory" "$id" --out work/second
```

Supply the same `--evidence FILE` used for discovery, if any. The first
three people are the focal person, left partner and right partner in
that order. A fourth person adds two comparisons substituting that
partner for each original partner in turn. Each triple uses its own
jointly observed markers. Changes can therefore reflect coverage as
well as participation.

The command checks the panel, evidence, people, assay order and both
witnesses against the selected junction ID. Use a trusted inventory
and retain the original inputs. Checksums cannot authenticate the
biological evidence. The window spans both arms, including any space
between them, with inclusive physical bounds and half-open genetic
bounds. Use `--window 1 0 48` instead of `--junction DIRECTORY ID`
for a manual window. Manual windows use the supplied cM bounds alone.

### How to read the reports

1. Start with `review.tsv`. The columns refer to positions in the
   observation file, numbered from one. Inspect the counts and the
   widest gaps, including the window ends. The full analysis assumes
   no additional call errors. The other rows repeat it with a 1%
   independent allele error probability, every other eligible position,
   or positions at least 0.02 cM apart. Error sensitivity averages over
   the possible true alleles. It does not alter the input.
2. Inspect `profile.tsv` for local support in half-cM bins on the full
   observations. Transition (`ts`) and transversion (`tv`) markers are
   separate. The four log scores compare matching the first partner,
   the second partner, both on one copy or both on opposite copies with
   independence. Empty bins have `NA` scores.
3. Read `models.tsv` for the competing explanations, marker scores and
   estimated locations. Nine constant assignments include independence,
   one continuing partner and sharing throughout. Both directions of a
   direct switch compete with a gap, overlap on one copy or overlap on
   opposite copies. The `_start` and `_end` rows allow just one edge of
   a gap or overlap inside the window. For example, `overlap_end` permits
   a partner to continue after the other leaves. The assignment sequence
   spells out the copies used within each stretch. Letters cannot establish
   parental continuity between stretches.

The fit maximizes the transition log score on a 0.25 cM grid. Each
outer stretch must span at least 4 cM and a middle stretch at least
0.5 cM. Windows shorter than 8.5 cM lack room to compare all shapes.
The supported window length is at most 1,000 cM. A boundary costs
four natural log units. `first_fit` names the highest penalized score,
`lead` gives the difference from the runner-up, and `low_cost` and
`high_cost` repeat the comparison at two and eight units. Transversions
evaluate each model at its transition positions with the same primary
penalty. `tv_margin` compares the transition winner to the strongest
other model on those markers. The loss columns measure distance from
the best penalized score in each marker class.

For a given shape, the low and high positions span fits within two
transition log units of its optimum, allowing the other boundary to
vary. These are descriptive ranges. They can contain poorly supported
interior points. They are neither joint confidence intervals nor a map
of historical recombination. A single boundary appears in both position
columns. When optima tie the displayed positions represent one fit.
Inspect the marker counts between two fitted boundaries.

The report flags `insufficient_evidence` for an absent marker class or
a combined gap greater than 2 cM, and withholds positions. Without
transitions or enough span it skips the model fits. A lead below two
units or a different winner under another penalty gives `competing_models`.
Lack of a positive transversion margin gives `marker_disagreement`.
Even `review_only` describes a ranking. Disjoint unphased observations
leave parental origin unidentified. Use the separate
[family order check](LOCI.md#review-original-marker-observations)
when the additional people have uncertain roles in a recorded family.

## Follow the carriers of a proposed core

```sh
d=work/demo
genetic-kinship breakpoints "$d/panel.jsonl" --people center left right peer \
    --observations "$d/calls.npz" --core 1 20 28 --out work/flanks
```

Alternatively, pass `--locus DIRECTORY ID` for a three- or four-person
row from `loci.tsv`. The flanks then lie outside both the physical and
genetic boundaries of the locus. In either case, **sharing within the
core is an assumption**. The model follows the group for up to 24 cM
on either side in half-cM bins, stopping at the genetic map origin on
the left. A carrier may leave the group, and cannot rejoin. Fewer than
two remaining carriers give the state `none`. Each membership change
costs four log units, including the first change from the assumed core.

In `carriers.tsv`, the favored set in each observed bin maximizes the
score of the entire flank. `alternatives` includes all sets within two
units of that maximum. `margin` compares the best two sets. Ties have
no favored set. Empty bins have status `unobserved` and no assigned
members, although continuity assumptions can affect neighboring bins.
The report repeats the full analysis by marker class, at the alternative
error rate, with thinning and spacing, and with each person omitted.
Omissions recompute eligibility. Column numbers always refer to the
original observation order.

## Scope of the evidence

The [public simulation study](https://github.com/dgoldman0/adna-cross-site-kinship/tree/main/33_breakpoint_review)
found that one-centimorgan gaps often resembled immediate switches.
It also showed how much exact carrier recovery depends on marker density.
This implementation adds both directions of each shape, partial changes,
additional error and marker comparisons, and checks of the other
participants. The study's recovery rates do not calibrate these expanded
comparisons. Correlated markers, population differences and selection
of the region can all affect the scores. Neither analysis assigns a
relationship, reconstructs an ancestral sequence or dates a founder.

For array use without Discovery, call `genetic_kinship.review_breakpoints`
or `genetic_kinship.review_carriers` with the observation dictionary and
a `(chromosome, start_cm, end_cm)` tuple. These return tables of rows
and field names. The caller supplies identity, role and map checks.
