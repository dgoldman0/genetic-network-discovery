# Scan aligned modern profiles against a historical network

Use `profile_scan.py` in a source checkout with Python 3.10 or later and
NumPy. The scanner starts from aligned calls. The study supplies the
genome build, marker alignment, frequency estimates, phasing, quality
filters and control pairs. Keep these inputs and every result directory
private. The scanner reads public network files without writing entries,
links, work requests or register state.

## Prepare the reference once

A reference combines the historical observations with the marker map and
the comparison data used to nominate modern windows. The graph can change
independently. Set the shell variables below to the appropriate input
directories and the genome build declared in the panel.

```sh
python3 -B -m tools.profile_scan prepare --bundle "$bundle" --reference "$reference" \
    --build "$build" --out work/prepared
```

Use a fresh output directory for each command. A successful command writes
a manifest with file checksums. The prepared directory contains memory-mapped
historical calls, modern grids, marker coordinates, frequencies and optional
local reference frequencies. It can serve multiple sets of queries.

### Historical bundle

Use the [packed bundle format](README.md#pack_panelpy--plink-19--eigenstrat-to-adaptive-kinship-bundle).
Supply one primary row per person. The roster's `genetic_id` must match
the person's identifier on the network. Keep unique `master_id` values.
Use biallelic autosomal markers in chromosome and strictly increasing
physical order within each chromosome. The genetic map must be nondecreasing
within each chromosome. Use the same order and allele polarity throughout.

For a subset requiring local replication, fill `local_family` and mark one
`local_representative` per family with `1` in `panel.tsv`. Leave
`local_family` empty elsewhere. The repeat estimates frequencies from
the other families' representatives and requires at least ten observed
representatives at a site. A diploid hit in this subset must pass both
screens. Copy-specific scans exclude this subset.

### Reference directory

Use a separate directory for the reference. Each NumPy archive includes
`snp_sha256`, the lowercase SHA-256 digest of the exact `markers.snp`
file. A digest checks declared alignment. Review build, strand,
reference alleles and frequencies before writing it.

| File | Contents |
|---|---|
| `map.npz` | `q` holds the background frequency of the allele coded by dosage 2 at each marker. Optional `cm` retains higher precision within 0.0001 cM of the marker file. Optional Boolean `tv` must match its transversion mask. For [backward snowballing](experimental/BACKWARD_SNOWBALL.md), include `array_sites` covering the full aligned modern arrays before filtering. |
| `<grid>.npz` | Each additional archive defines a modern comparison grid. Use increasing zero-based marker indexes `loc`, modern frequencies `p` strictly between zero and one, a dosage matrix `g` with partners in rows and selected markers in columns, and unique string `ids` in row order. Optional `views` contains one comma-separated list of report groups per partner. |
| `windows.tsv` | Required with grids. Supply `window chrom start_bp end_bp start_cm end_cm left mid right`. Each unique window identifies two slices of the full marker array, `[left, mid)` and `[mid, right)`. Bounds in base pairs are one-based and inclusive. |
| `centromeres.tsv` | Required for the direct copy scan. Supply `chrom cent_start cent_end` in base pairs for every represented chromosome. |

All tables use tabs and a header. Use Unicode strings, ordinary numeric
arrays and no pickled objects. Here is the array layout for an already
harmonized diploid comparison grid.

```python
from hashlib import sha256
import numpy as np

digest = sha256((bundle / "markers.snp").read_bytes()).hexdigest()
np.savez(reference / "map.npz", snp_sha256=digest, q=background_frequency)
np.savez(reference / "common.npz", snp_sha256=digest, ids=partner_ids,
         loc=marker_indices, g=partner_dosages, p=partner_frequency)
```

The partner screen and historical contrasts follow the
[public backward placement method](https://github.com/dgoldman0/jewish-genetics/tree/8f9b19d947c823b72f008344a082aa55c1532f56/modern_placement/04_backward).
The [public modern network study](https://github.com/dgoldman0/adna-cross-site-kinship/tree/55a7070a9353e8bbc1eb403e4961be6c944020a4/12_modern_network)
describes local replication and interval continuity. Choose a comparison
population, windows and controls appropriate to the study before screening.

## Supply a single profile or a group

Place `profiles.tsv` and `calls.npz` in the query directory. A single
observed profile needs only `profile`, `person` and `kind`. This example also
shows two phased copies and an inferred comparison copy.

```text
profile	opposite	template	person	kind
sample			S	observed
left	right	sample	L	phased
right	left	sample	R	phased
other	right		R	inferred
```

Each `profile` uniquely identifies an input row. Reuse a `person` code
for multiple representations of the same subject. Use `observed` or
`imputed` for diploid calls. A `phased` or `inferred` row requires a
different comparison copy in `opposite`. For two copies that can explain a
diploid profile's partner matches, name each other as opposites and supply
that diploid profile in both `template` cells. The scanner accepts these
relationships as study inputs. It does not infer parentage.

```python
np.savez(queries / "calls.npz", snp_sha256=digest,
         profile=["sample", "left", "right", "other"], calls=aligned_dosages)
```

Use a `uint8` matrix with one row per listed profile and one column per
marker. Codes are 0 and 2 for opposite homozygotes, 1 for a heterozygote
and 3 for missing. Single copies use 0, 2 and 3. Preserve the same dosage
convention for the modern grids. The historical bundle uses these codes
packed four per byte.

Optional `starts.tsv` freezes a previous partner selection. Supply
`profile seed window grid partner`, with a unique seed per profile and
one row per nominated partner window. Profiles represented in this file
use only those starts. Other diploid profiles run partner selection.
Use frozen starts only with the query and reference that produced them.

## Run the scan

Set `collection` to a release directory with `merged.jsonl` and
`context/merged/pedigrees.jsonl`. Use either command as needed.

```sh
python3 -B -m tools.profile_scan scan --prepared work/prepared --queries "$queries" \
    --profile sample --collection "$collection" --out work/one
python3 -B -m tools.profile_scan scan --prepared work/prepared --queries "$queries" \
    --collection "$collection" --out work/group
```

Repeat `--profile` for a subset. All required comparison rows must remain
in the input. A selected copy still uses its opposite and any specified
template, even when only the copy is reported. Omit the graph options
to save just the genetic screen. For a standalone release, use
`--panel FILE` and supply its `--evidence FILE` when available.

Read `summary.tsv` first. It lists every selected profile, including
profiles without matches. `starts.tsv` records the modern partners.
`assignments.tsv` reports opposite homozygote counts for the two copies
at each partner window. `entries.tsv` preserves the matching interval,
source profile, scores, mode and local replication decision. Only
`kept=1` rows enter traversal.

* **Diploid.** The scanner excludes close modern partners and tests the
  remaining pairs on both halves of each window. It uses the alleles the
  two partners resolve together to score historical observations.
* **Template.** The scanner assigns a partner window to the better matching
  copy, both copies when both have at most one conflict, or neither when
  higher conflict counts tie. It scores each assigned copy separately.
* **Direct.** A second scan compares single copies to the full archive on
  12 cM windows at 6 cM steps outside centromeres. It requires a stronger
  match than the opposite copy on both halves. It retains the highest
  scoring nonoverlapping windows per copy and historical person.

The historical screen tests centered allele sharing and transversions in
both halves, checks contributions from both allele states and fits a
two-state tract model. These are screening criteria. Examine controls
before interpreting the scores as evidence of relatedness.

## Test an earlier match outside the modern arrays

For diploid partner windows, add
`--protocol tools/experimental/backward-snowball-v1.json` to `scan` to
save weaker historical targets alongside the original entries. Then use
`extend` to compare the two historical people on the same interval and
`exchange` to repeat the comparison with substitutes from the same site.
The [backward snowballing protocol](experimental/BACKWARD_SNOWBALL.md) gives the
required marker union, date rules, matching groups and replay commands.

## Revisit the same matches after a network update

```sh
python3 -B -m tools.profile_scan routes --prepared work/prepared --scan work/group \
    --collection "$updated_collection" --min-validation V1 --out work/review
```

This reads saved entries, the roster and coordinates without opening
genotype matrices. The new graph must retain the build and every screened
historical identifier. Review changes in assay identity separately.
Additional people can occur along a path. Finding their direct matches
requires their aligned genotypes and a new screen.

The scan's `routes/` directory and a separate `routes` run both contain
`paths.tsv` and `shared.tsv`. Paths follow measured links after projecting
their physical endpoints onto the prepared genetic map. Every step must
retain a common physical interval and the panel minimum genetic length.
The calendar rule checks joint birth-year feasibility. The mean rule
requires nonincreasing mean dates. Use [reviewed date overrides](../PEDIGREES.md#which-years-can-fit-together)
with `--dates`. The two rules are separate sensitivity checks.

For each seed, origin, destination, view and rule the report selects a
shortest path, then prefers the longest overlap and strongest minimum
validation tier. `multi` reports whether any permitted path has multiple
links. Supply `--validation FILE` to annotate paths. With a collection,
`--min-validation` loads the corresponding
[pair reviews](../PAIR_VALIDATION.md) automatically.
`shared.tsv` lists overlaps between retained profile entries at the same
historical person. The overlap alone cannot establish a shared chromosome
copy. Related profiles and repeated views are dependent observations.

## Validate selected pairs together

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m tools.profile_scan validate --prepared work/prepared \
    --queries "$queries" --scan work/group --pairs-tsv "$pairs" \
    --entry-windows --workers 4 --out work/check
OPENBLAS_NUM_THREADS=1 python3 -B -m tools.profile_scan validate --prepared work/prepared \
    --queries "$queries" --scan work/group --pairs-tsv "$more_pairs" \
    --reuse work/check --out work/recheck
```

Each row of the tab-separated pair list names one profile and one historical
person in columns `a` and `b`. An explicit list selects exactly those
pairs, including any study controls. Otherwise the command audits retained
pairs present in the cohort. `--entry-windows` adds each pair's own matching
intervals to the four-way segment checks. Inspect `pairs.tsv` and
`stage2/validation_summary.tsv`, `peers.tsv`, `substitutions.tsv` and
`tracts.tsv`. An empty pair list from the screen skips fitting.

The population fit includes the selected profiles. Use repeated
`--profile` options to choose which representations enter it. Profiles
without calls are omitted. All query rows are excluded from the peer pool.
By default the validator samples one allele at heterozygous sites with a
fixed seed. The diploid entry scan retains heterozygotes.

Use `--cohort DIR` for a separately prepared historical peer bundle.
A larger marker set must contain every query marker in order with the same
identifier, chromosome, position and ordered alleles. Extra sites stay
missing in queries. For entry audits use the same genetic map. Review
`--peer-min-snps`, `--peer-min-ratio` and repeated `--peer-exclude-col COL=VAL`
for the cohort. Optional `--with-pedigree-model`, `--with-genetic-kinship`
and `--loco` use the [Stage-2 model hooks](README.md#stage2_validatepy--parameterized-stage-2-nearest-peer-validation-runner).

Add `--global-screen` for genome-wide nominations. Without a pair list,
eligible leads augment the entry pairs and identity holds are excluded.
The global screen uses query rows for the duplicate guard and retains the
full marker set for its population fit. Use `--basis-ids FILE` to specify
a reviewed historical basis. This fit and the default targeted fit have
different calibration rules. Both require quadratic population matrices.
Choose `--count-backend cuda` or `--count-backend rocm` for GPU counting
and `--gpu-memory-mib` to cap the workspace. The window screen runs on CPU.

One validation run shares a decoded cohort and a single population fit
across all pairs. The saved embedding includes the full pairwise ratio
matrix. Use `--reuse` with the same reference, queries, cohort, profile
selection, backend and fit options. The command checks input, implementation
and output digests before loading the fit. Changing the pair list or peer
criteria permits reuse. A new roster, new calls or a different basis
requires a fresh fit. This preserves the statistical dependence on which
profiles were fitted together.
