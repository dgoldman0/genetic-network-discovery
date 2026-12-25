# Which people might share a copy at this position?

Start with a panel of historical intervals. Discovery finds the places
where every pair in a group overlaps. Genetic Kinship can then compare
observations at those positions under competing explanations. For
example, two people may each match a different copy in the same third
person. Even when every pair overlaps, the observations can favor that
explanation over one common copy.

Both tools write to a fresh report directory. They leave the panel,
register and measurement queue unchanged. The search uses the panel's
minimum overlap. Neither the number of matches nor the local marker
scores yield an ancestral date.

For adjacent or partially overlapping segments, use the optional
[junction search and breakpoint review](BREAKPOINTS.md). It compares
the evidence along a chromosome even when the two partners have
no measured link to each other.

## Search a public panel

From the repository root with Python 3.10 or later, run

```sh
panel=applications/jewish/update/outputs/panel.jsonl
python3 -B -m genetic_network.loci "$panel" --out work/intervals
```

The installed command is `genetic-network-loci`. The example panel
contains 139 historical intervals. The three comparisons among
I13862.AG, I14738.SG and ROQ4 overlap on chromosome 10 from base
79,258,451 through 92,472,343. The common genetic span is 16.3968
centimorgans (cM). The report retains all three supporting references.

* `intervals.tsv` indexes eligible measured links and any separate
  candidate intervals, including inputs shorter than the overlap
  minimum. It records any reviewed relationship on each pair.
* `loci.tsv` lists pairs, triples and quartets by position. Each row
  identifies a group and the intersection of all its pair intervals.
  The `people`, `families` and `sites` columns contain parallel JSON
  arrays. Each entry in `references` gives two people and their evidence
  reference. Identical intersections for the same group and source
  share one row with one deterministic set of witnesses. Other
  intersections remain visible. Groups and intervals may overlap.
* `people.tsv` includes everyone eligible, including people without a
  link. It gives the assay, family block, site when available, number
  of intervals in the search and [calendar bounds](PEDIGREES.md#which-years-can-fit-together).
  When every person has bounds, `gap_years` in the locus table is
  the positive distance between the latest lower bound and earliest
  upper bound, or zero where the ranges overlap. Missing dates give
  `NA`. These are possible birth years.
* `summary.tsv` records the release, search options, counts and
  digests of the supplied evidence and indexed intervals.

Use `--region CHROM FIRST_BP LAST_BP` to retain intersections touching
an inclusive physical range. The search preserves the full coordinates.
Use `--max-size 2` or `3` to limit enumeration in dense panels. A
quartet requires six intervals on one chromosome that intersect in
both base pairs and cM. Discovery partitions intervals by `map_id`
when present (falling back to `network`), so overlapping studies on the
same verified coordinate map can intersect while distinct coordinate
maps stay separate even on the same genome build. Blank labels represent
the panel's own map. A study comparing different maps must reproject the
physical endpoints onto a common map before supplying a combined screen.

## Supply the evidence and family constraints

`--evidence FILE` accepts the [pedigree file](PEDIGREES.md#the-optional-file)
with recorded relationships, birth ranges and identity holds.
`--dates FILE` supplies reviewed calendar overrides. `--state FILE`
includes supported returns from an existing read-only register.
Reserved people, held pairs and pairs masked by `--hide A B` cannot
support any group. Hiding removes that comparison and its relationship
label before grouping. A hold stays in force.

The default retains family overlaps. `--independent` requires distinct
family blocks in each locus and leaves the interval index available
for review. Recorded relationships and parent–child comparisons unite
blocks transitively. Supply additional exclusions with `--blocks FILE`,
one JSON object per nonreserved person. Use the panel digest for
`release` and assign the same `family` string to everyone in a block.

```json
{"release":"PANEL_DIGEST","person":"A","family":"family_1"}
```

The effective family identifier is the first member in lexical order.
Without evidence or blocks each person begins separately. Distinct
blocks alone cannot establish unrelatedness.

Use `--screens FILE` to include interval candidates supplied by a study,
including people without measured links. Each JSON Lines row describes
one candidate interval.

```json
{"release":"PANEL_DIGEST","build":"GRCh37","source":"screen_v1","a":"A","b":"B","span":[3,41000000,55000000,"64","72"],"ref":"run1/pair17"}
```

Supply a reconciled row per pair, span and source on the [panel
coordinate system](FORMAT.md#input-panel). Use a distinct source per
map and screening protocol. Screen rows can combine only with other
rows of that source. They retain `basis=screen` throughout. The study
owns marker preparation, duplicate checks and interval detection. The
inventory cannot infer intervals from a genome-wide score, a family
record, a proposal or a Y or mitochondrial label.

## Try the two commands together

With Discovery and Genetic Kinship installed, run

```sh
OPENBLAS_NUM_THREADS=1 python3 -B examples/locus_review.py work/locus-demo
```

The [example](examples/locus_review.py) creates synthetic unspaced
observations for a parent, a child and two other people. The inventory
has six screened pairs and no measured link. The script takes the
quartet's locus ID into the marker comparison. At base 40,000 it splits
the region into two parts. On the left all four people carry the same
copy. On the right the two additional people carry the parent's other
copy. Each marker contributes a single observed allele per person.

In `copies/flanks.tsv`, the parent–child comparison uses 1,024
observations per side and marker class. The common copy leads by 37.31
natural log units on transitions and 18.64 on transversions on the
left. On the right the competing assignments lead by 70.46 and 63.80.
The two sides explain why a single score across a physical gap can
conceal a change in local support.

To review a selected row again with the installed command, use

```sh
d=work/locus-demo
id=$(awk -F '\t' '$5 == 4 {print $1}' "$d/inventory/loci.tsv")
genetic-kinship copies "$d/panel.jsonl" --people parent child third fourth \
    --parent-child --evidence "$d/arms.jsonl" --observations "$d/calls.npz" \
    --locus "$d/inventory" "$id" --split-bp 40000 --out work/second-review
```

## Review original marker observations

Use a trusted inventory and supply the same panel, pedigree evidence
and people. The locus ID binds the release, source, evidence class,
unordered people and coordinates. The order of `--people` must match
the observation columns. Use `--window CHROM LO_CM HI_CM` instead of
`--locus DIRECTORY ID` for explicit windows. Repeat that option for
adjacent windows. Genetic coordinates include the lower bound and
exclude the upper. A selected inventory row also limits positions to
its inclusive physical bounds. `--split-bp` takes one window and places
the named base on the left.

Supply a NumPy NPZ with scalar string `release` equal to the panel
digest, scalar `marker_stage` set to `unspaced`, ordered string vectors
`people` and `assays`, and one row per position. Supply integer autosomes
`chrom`, positive integer bases `bp`, genetic positions `cm`, Boolean
transversion flags `tv`, integer outside reference counts `ones` and
`zeros`, and a positions-by-people integer matrix `calls`. Use 0 and 1
for observed alleles and 2 for missing calls. Order positions by chromosome and increasing
base, with nondecreasing cM within a chromosome. Use one harmonized
map and a reviewed outside reference set for each run. Repeat with
another reference set to check sensitivity. File identity checks
cannot verify those biological choices.

The calculation keeps positions with both alleles observed at least
twice among at least 14 outside calls. It requires every member of the
current comparison to have an observation. A pair and a triple can
therefore use different positions. All assignments within one comparison
use identical positions. Estimate the frequency of allele 1 as
`(ones + 0.5) / (ones + zeros + 1)`. Each person contributes either copy
with equal probability. An assignment such as `AB/AC/AD` gives each
person copy A. `AB/AC/BD` has two matches through different copies
of the first person. In `AB/AC/BC` every pair matches and the three
have no common copy.

* `assignments.tsv` compares two pair patterns and nine triple patterns
  against independent copies. `--parent-child` also compares 45 four-person
  assignments. It requires the first two people to be a recorded parent
  and child in that direction. T is the shared transmission in `TU/TM`.
  The reference `TU/TM/VW/XY` gives both additional people independent
  copies. Letters label copies only within the current assignment.
* `checks.tsv` reports the best common-copy score minus the best
  alternative on transitions (`ts`) and transversions (`tv`) separately.
  The whole interval has `omit=0`. Values 1–4 each remove one quarter
  of the genetic span. Columns are numbered from one in observation
  order. The widest internal physical gap has its two bounding bases.
  The widest genetic gap can occur elsewhere. Empty selections give
  zero observations and `NA` scores. A tie gives zero difference and
  representative labels. Check the full assignment table for ties.
* `flanks.tsv` gives the optional split results. `summary.tsv` identifies
  the observations, release, people and review mode.
* With `--parent-child --check-order`, `order.tsv` compares the original
  common-copy advantage with the advantage after swapping columns 3
  and 4 on the same markers. Only the fourth role can share the child's
  other copy. The `reversed` flag identifies opposite signs. A zero
  advantage is a tie. Omit the option for the original tables.

The scores sum marker contributions and can reuse correlated observations.
They describe sensitivity to the listed copy assignments. They cannot
establish phase, a specific pedigree, statistical significance or the age
of a common ancestor. Keep the individual pair evidence when a group
comparison remains unresolved.
