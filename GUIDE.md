# Toolkit guide

Run the examples from the repository root or the `source/` directory in
the [combined release](RELEASE.md).

* [Screen prepared genotypes](#screen-prepared-genotypes), [choose a counting backend](#choose-a-counting-backend)
  or [prescreen a large archive](#prescreen-a-large-archive).
* [Find a third person from a shared interval](#find-a-third-person-from-a-shared-interval).
* [Search a reviewed network](#search-a-reviewed-network) and
  [track independent measurements](#track-independent-measurements).
* [Compare family histories and chromosome copies](#compare-family-histories-and-chromosome-copies)
  using the original marker observations.

The [research workflow](RESEARCH_WORKFLOW.md) follows a synthetic family
through all the packages.

## Install the toolkit

In a fresh environment with Python 3.10 or later, install the packages
you need.

| Task | Command from the source root |
|---|---|
| Search a network, pedigree, locus or lineage | `python3 -m pip install .` |
| Screen pairs and review segment stability | `python3 -m pip install ./adaptive_kinship` |
| Fit an assumed family path without a network | `python3 -m pip install ./genetic_kinship` |
| Fit families or compare chromosome copies with a Discovery panel | `python3 -m pip install . './genetic_kinship[network]'` |
| Run the complete research workflow | `python3 -m pip install . ./adaptive_kinship ./genetic_kinship` |

Discovery uses only the Python standard library. The numerical packages
run on Linux with NumPy and `g++` (C++17). Adaptive Kinship also needs
SciPy and `gcc`. Pip installs the Python dependencies. The compilers must
be available when the numerical commands run.

## Command reference

Each installed command accepts `--help` and `--version`. From the checkout,
`python3 -B -m MODULE` accepts the same arguments. Use a fresh `--out`
directory for each report unless you are replaying a saved analysis.

| Installed command | Module | Purpose |
|---|---|---|
| `adaptive-kinship` | `adaptive_kinship` | Screen pairs, test stability, compare matched pairs and review first-degree relationships |
| `genetic-network` | `genetic_network` | Follow measured links, check placements and manage measurement requests |
| `genetic-network-pedigrees` | `genetic_network.pedigrees` | Find intermediaries and test family roles against dates |
| `genetic-network-loci` | `genetic_network.loci` | Find overlapping intervals and changes of partner |
| `genetic-network-lineages` | `genetic_network.lineages` | Compare Y-chromosome and mitochondrial branches |
| `genetic-kinship` | `genetic_kinship` | Fit joint histories and compare local inheritance patterns |

## Screen prepared genotypes

[Adaptive Kinship](adaptive_kinship/README.md#prepare-the-panel) accounts
for differences in background sharing across populations. It fits a model
on one set of chromosomes and predicts how often each pair should differ
on the held-out chromosomes. Regional analysis refines that expectation
along each chromosome.

Use a roster (`panel.tsv`), packed genotypes (`panel.npz`) and an ordered
GRCh37 map (`markers.snp`). The [source tools](tools/README.md)
can prepare these files from public archives. For the synthetic example,
generate the bundle and run the following commands in the same shell.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
python3 -B adaptive_kinship/tests/synthetic_panel.py --family work/demo

bundle=work/demo
adaptive-kinship screen --roster "$bundle/panel.tsv" --archive "$bundle/panel.npz" \
    --snp "$bundle/markers.snp" --out work/screen --moments work/moments.npz \
    --fit-cache work/fit.npz
adaptive-kinship stability --roster "$bundle/panel.tsv" --archive "$bundle/panel.npz" \
    --snp "$bundle/markers.snp" --out work/stability --moments work/moments.npz \
    --fit-cache work/fit.npz
adaptive-kinship background --roster "$bundle/panel.tsv" --archive "$bundle/panel.npz" \
    --snp "$bundle/markers.snp" --out work/background --cache work/checkpoints \
    --fit-cache work/fit.npz
```

| Report | What to check |
|---|---|
| `work/screen/screen.tsv` | Resolve identity warnings before interpreting flagged pairs. Add `--all-pairs` to `screen` to see exclusions and unflagged pairs. |
| `work/stability/pairs.tsv` | Check whether the same interval recurs across marker selections. Use `draws.tsv` and `tracks.tsv` to see how its position changes. |
| `work/background/pairs.tsv` | Compare the signal with matched pairs. A high rank among few suitable comparisons gives limited evidence. |

### Pack genotype rows

If your calls already follow the roster and marker file, use
`pack_dosage` to create the `packed_mat` array for `panel.npz`. Supply a
nonempty NumPy `uint8` matrix with one row per assay and one column per
marker. Codes 0, 1 and 2 count copies of the same allele at a given site.
Use 3 for missing calls.

```python
import numpy as np
from adaptive_kinship.packed import pack_dosage, unpack_dosage

calls = np.array([[0, 1, 2, 3, 2], [3, 2, 1, 0, 0]], dtype=np.uint8)
packed = pack_dosage(calls)
print(packed.tolist())
rows, markers = calls.shape
decoded = unpack_dosage(packed, np.arange(rows), np.arange(markers))
np.testing.assert_array_equal(decoded, calls)
```

The result is `[[27, 191], [228, 63]]`. The first byte holds four calls,
starting with the high two bits. The second holds the fifth call and
three unused slots filled with 3. Decode only the columns present in
the map. Repacking can change unused bits, so retain the source bytes
if you need an exact copy.

Before saving the [panel](adaptive_kinship/README.md#prepare-the-panel),
check the assay IDs, marker order and allele orientation against your
inputs. Store the IDs and marker file digest alongside `packed_mat`.

### Read selected markers from a large panel

Use `selected_calls` when you need a few columns from every assay.
The example stores the map digest with the packed rows above and reads
the last marker first. Column numbers start at zero.

```python
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from adaptive_kinship.bundle import digest
from adaptive_kinship.mapped import selected_calls

ids = ["A", "B"]
marker_file = b"m1 1 0 10 A G\nm2 1 0 20 C T\nm3 1 0 30 G C\nm4 1 0 40 T A\nm5 1 0 50 A C\n"
marker_digest = sha256(marker_file).hexdigest()
with TemporaryDirectory() as directory:
    path = Path(directory) / "panel.npz"
    np.savez(path, packed_mat=packed, genetic_id=ids, snp_sha256=marker_digest)
    archive_digest = digest(path)
    subset = selected_calls(path, [4, 0], ids=ids, marker_count=markers,
                            marker_digest=marker_digest, archive_digest=archive_digest,
                            block_rows=1)
print(subset.tolist())
```

The result is `[[2, 0], [0, 3]]`. For an existing panel, take the archive
digest from a trusted manifest. Verify the marker file against its own
digest and supply its full marker count, including sites you plan to
exclude. Keep the archive unchanged throughout the read.

The reader checks the entire archive digest, then maps up to `block_rows`
assays at a time. It requires an uncompressed, row-major `packed_mat`.
Reducing the block size limits how much of the file can be mapped at once.
Allow another byte per assay per requested column for the decoded result.

### Compare diploid sharing at a marker

With unphased diploid calls, you can ask whether each autosomal marker
favors sharing one or two copies by descent over sharing none. For each
person and marker, supply a row of posterior probabilities for zero, one
and two copies of the counted allele. Align the rows and allele choices
with the frequency vector. Omit sites missing in either person.

```python
from adaptive_kinship.diploid import cotterman_log_ratios

first = [[1, 0, 0], [1, 0, 0]]
second = [[1, 0, 0], [0, 0, 1]]
scores = cotterman_log_ratios(first, second, [0.5, 0.5], error=0.01,
                              frequency_floor=0.05, ratio_floor=1e-10)
print(scores.round(2))
```

The columns give natural log ratios for zero, one and two shared copies.
At the first marker both people have the same homozygous call. The scores
are `[0, 0.69, 1.38]`. Opposite homozygotes at the second give
`[0, -4.61, -4.61]` because the example mixes each sharing model with
one percent independent draws.

Choose that mixture and both numerical floors for your inputs. The
frequency floor bounds both allele frequencies. The ratio floor bounds
the denominator and the weighted ratio before taking logs. For likelihood
ratios, the two posteriors must use independent Hardy–Weinberg priors at
those same bounded frequencies. Check the priors used during imputation
and account for linkage before combining evidence across markers.

### Find the stretch shared by several scans

Choose two or more scans of one pair and verify that they use the same
genome build and genetic map. Supply one list per scan, with each interval
given as a chromosome number and two positions in centimorgans (cM).
This example asks where three scans agree for at least 18 cM.

```python
from adaptive_kinship.regional_segments import intersect_tracks

tracks = [
    [(2, 3, 27), (5, 2, 22)],
    [(2, 5, 25), (5, 7, 23)],
    [(2, 6, 24), (5, 10, 25)],
]
print(intersect_tracks(tracks, minimum=18))
```

The result is `[(2, 6, 24)]`. On chromosome 5 the common stretch runs
from 10 to 22 cM, so it falls short. Choose a positive minimum for your
comparison. This leaves the screen and stability rules unchanged.

Use consistent numeric types across scans. The function checks lengths
and returns endpoints without rounding. It keeps each qualifying
combination of intervals, so merge overlapping results before summing
total coverage. Scans of the same data test repeatability and can share
the same sources of error.

### Review a first-degree pair

Use the [first-degree review](adaptive_kinship/README.md#compare-full-siblings-with-a-parent-and-child)
when independent evidence supports that degree of kinship. The demo
includes a parent and child (`S08` and `S10`) and full siblings (`S10`
and `S11`). Keep the full panel for background estimation.

```sh
adaptive-kinship first-degree --roster "$bundle/panel.tsv" --archive "$bundle/panel.npz" \
    --snp "$bundle/markers.snp" --pair S08 S10 --pair S10 S11 \
    --moments work/moments.npz --fit-cache work/fit.npz --out work/review
```

For conditional results in `work/review/summary.tsv`, a positive `delta`
favors siblings and a negative value favors a parent and child. Check
whether the preference holds across marker sets and chromosome omissions.
Use `--roh` to test the effect of independently estimated runs of homozygosity.

### Choose a counting backend

Adaptive Kinship and the [global prescreen](#prescreen-a-large-archive)
decode adjacent genotype calls in a single lookup per packed byte. Both
use NumPy by default. A GPU can count sites observed in both profiles
and mismatches at those sites, across all markers and separately across
transversions. Model fitting stays on the CPU, as do Adaptive Kinship's
frequency weighting and segment checks.

| Hardware | Option | Runtime |
|---|---|---|
| CPU | `--count-backend numpy` | No GPU libraries required |
| NVIDIA GPU | `--count-backend cuda` | NVIDIA driver and NVRTC with its builtins |
| AMD GPU | `--count-backend rocm` | HIP runtime and HIPRTC |

All Adaptive Kinship commands accept these options. If the requested
backend cannot start, check the [runtime library paths](adaptive_kinship/README.md#gpu-counting-and-regional-memory).
To compare with the saved CPU run, replay the stability analysis on
NVIDIA as shown, or replace `cuda` with `rocm` on AMD. Omitting
`--moments` forces a fresh calculation of the genome-wide counts.

```sh
adaptive-kinship stability --roster "$bundle/panel.tsv" --archive "$bundle/panel.npz" \
    --snp "$bundle/markers.snp" --out work/stability --count-backend cuda --replay
```

### Manage memory and reuse results

**GPU workspace.** Both screens split comparisons into blocks sized
to fit the available device memory. Use `--gpu-memory-mib` with a GPU
backend to cap the counting buffers in mebibytes. Smaller blocks can
require more transfers. The driver and compiler use additional memory.

**System RAM.** Pair matrices grow quadratically with the number of
profiles. A first-degree review still fits the full panel, even for a
single nomination. It then ranks peers for the nominated people using
the whole panel. In Adaptive Kinship, `--pair-batch-size` sets how many pairs
receive regional corrections together in `stability`, `background` and
`first-degree`. Smaller batches reduce temporary storage.
If all scorable pairs fit in a batch,
`stability` and `background` can keep their window corrections during
scoring. Otherwise they save RAM by recalculating corrections for the
pairs selected for segment review. Use `--workers` on these two commands
to set the number of CPU processes for segment checks.

**Caches and replay.** The commands above save two stages of work.
`--moments` lets `screen`, `stability` and `first-degree` share genome-wide
counts across backends. `background` stores its counts and resumable
checkpoints under `--cache`.

All four commands can share a separate `--fit-cache` file. The first
run saves the global background. Later runs check the panel, statistics
and implementation before reusing it. You can change the nominated pairs
and keep both files. Regional window counts and segment checks still run.
Use fresh caches when the panel changes, and keep a single writer per file.
Selecting a smaller reference panel changes the estimated background.

Keep `implementation.tsv` with the results. Adaptive Kinship's `--replay`
compares tables without overwriting them and requires the original code.
Changing the implementation starts a separate set of background checkpoints.

### Prescreen a large archive

The `tools.prescreen_global` command runs from the source
checkout. It ranks genome-wide leads using its own population model.
By default it samples a single allele at heterozygous sites, whereas
Adaptive Kinship retains those calls in its mismatch counts.

To check only for duplicate profiles on the demo bundle, run

```sh
python3 -B -m tools.prescreen_global --bundle "$bundle" \
    --identity-only --out work/identity
```

Inspect `work/identity/identity_audit.tsv`. On a study panel, omit
`--identity-only` and choose a fresh output directory to produce
`prescreen_leads.tsv` and `embedding.npz` for [follow-up checks](tools/README.md).
For more than 2,000 profiles, include `--save-ratio-matrix` when you
want to reuse adjusted peer ratios for pair validation.
Query options narrow the duplicate check and filter reported leads.
The full prescreen still fits and scores the panel. Add `--audit-counts`
to CPU and GPU runs to [compare count digests](tools/README.md#decoding-and-optional-gpu-counting).

The [global prescreen benchmark](tools/experimental/prescreen_benchmark/batching.md)
and [Adaptive Kinship benchmark](adaptive_kinship/PERFORMANCE.md) distinguish
counting tests from complete runs and document the memory tradeoffs.

### Scan one profile or a group

Use the [profile scanner](tools/PROFILE_SCAN.md)
from a source checkout with NumPy. A network release supplies measured
links. The scanner also needs aligned historical genotypes, reference
frequencies and, for diploid queries, modern comparison profiles.
Prepare those inputs once. Keep the query files and results in private
working storage.

```sh
python3 -B -m tools.profile_scan prepare --bundle "$bundle" --reference "$reference" \
    --build "$build" --out work/prepared
python3 -B -m tools.profile_scan scan --prepared work/prepared --queries "$queries" \
    --collection "$collection" --out work/group
```

The scan includes every row in the query manifest. Add `--profile ID`
to select one row, or repeat it to select a group. Review `summary.tsv`
and `entries.tsv` before interpreting the paths and shared intervals
under `routes/`. A phased or inferred copy can help distinguish which
side of a family carries a match. Several views of the same DNA remain
dependent observations.

After a graph update, use `routes` to retrace saved matches. New direct
matches require the corresponding genotypes. To test earlier candidates
on the same interval at markers absent from both modern arrays, use
the [backward snowballing protocol](tools/experimental/BACKWARD_SNOWBALL.md).
It requires the full array marker lists at preparation. Use `validate` for a
separate comparison with unrelated peers. The [input and reuse guide](tools/PROFILE_SCAN.md)
explains which changes require another fit.

### Find a third person from a shared interval

Start with a [reviewed pair interval](#find-overlapping-regions-and-changes-of-partner)
and reliable diploid genotypes for both people. The
[consensus scanner](tools/scan_consensus.py) ranks candidates
at markers where the pair specifies an allele on a possible shared copy.
For example, A/A and A/C specify A. Two A/C calls leave the allele
unresolved.

Choose the candidate pool, full interval and shorter windows before
inspecting any candidate's endpoints. For distant matches, exclude
duplicates and the pair's known close relatives. Use [packed bundles](tools/README.md)
with identical marker files and aligned alleles. Keep heterozygotes
in the pair's bundle (`--het-policy keep`). For the frequency reference,
list ancestry-matched target IDs in the file named by `reference_ids`.
Here `C1` and `C2` are example pair IDs and `cm` denotes centimorgans.

```sh
python3 -B -m tools.scan_consensus \
    --bundle "$targets" --diploid-bundle "$diploids" --af-ids "$reference_ids" \
    --locus whole:chr1:20-32cm:C1,C2 --locus left:chr1:20-28cm:C1,C2 \
    --locus right:chr1:24-32cm:C1,C2 --specificity-all-loci --out work/consensus
```

Check coverage and conflicts in `loci_summary.tsv`. Use the ranks in
`specificity.tsv` to choose whom to examine. Compare them with a ranking
by the fraction of matching alleles among the same candidates. For each
hit, check `continuity_flag` in `hits.tsv` and inspect agreement with
each member of the pair across both halves and flanks.

If both members carry A/C, a candidate's A/A specifies A only under
the hypothesis that all three share a copy. Where the pair specifies A,
a reliable C/C call conflicts with that hypothesis. A single C from a
pseudo-haploid sample could come from the other chromosome.

Examine coverage, conflicts and transversions together to locate
changes in agreement. A high rank alone cannot establish continuous
inheritance, and the last conflict cannot locate an exact endpoint.
Checks that reuse the same imputed genotypes remain dependent.

If several searches involve members of one family,
[check what another relative adds](#check-what-another-relative-adds)
before treating the results as corroboration.

### Carry evidence into a network

Review identity, repeated assays, coverage, damage, dates and transversion
support. Check possible duplicates against ancestry-matched comparisons.
A low background mismatch rate can make unrelated people look unusually
similar in a pooled screen.

Keep leads, identity holds and family roles in the [pedigree evidence file](PEDIGREES.md#the-optional-file)
bound to the [panel](FORMAT.md#input-panel). Adding a measured link
requires [independent segment evidence](FORMAT.md#returning-an-independent-measurement).

## Search a reviewed network

These offline examples use only the Python standard library. They write
reports to `--out`, leave panels and registers unchanged and issue no
requests. Set `panel` once for the Erfurt and Tàrrega examples. For a
[public network release](https://github.com/dgoldman0/genetic-networks),
use its own identifiers and evidence files.

### Preview expansion and modern placement

```sh
panel=applications/jewish/update/outputs/panel.jsonl
python3 -B -m genetic_network expand "$panel"
python3 -B -m genetic_network expand "$panel" --root ROQ4
python3 -B -m genetic_network place "$panel" B0063 --out work/placement
```

`expand` follows supported links from registered origins or a named
historical person. Each step goes to someone with an equal or earlier
mean date. The queue spreads checks across origins and favors new
destinations. The ranking reflects sampling opportunities.

`place` starts with a modern participant's screened interval at a
historical origin. Each step keeps the overlap with the next supported
link in both physical and genetic coordinates. A route can continue
while the surviving interval meets the panel minimum, even without a
direct modern match at the destination. Whether the same chromosome
copy was shared throughout remains open.

In `work/placement/routes.tsv`, find the path containing `>`. Compare its
coordinates with the starting row for the same `seed`. The interval
narrows where it crosses the measured link. See `queue.tsv` for proposed
checks, `reviews.tsv` for previous decisions and `summary.tsv` for the
panel digest. The [backward search comparison](https://github.com/dgoldman0/adna-cross-site-kinship/tree/4f9a783bc6b0436f9ee9f1be7d7a84d3b447c447/19_backward_snowball)
examines how changes in priority affect the search.

### Check placements and missing pairs

```sh
python3 -B -m genetic_network placements "$panel" --out work/current
python3 -B -m genetic_network calibrate "$panel" \
    --blocks applications/jewish/measurement/outputs/blocks.tsv --out work/overlap-check
python3 -B -m genetic_network concordance "$panel" --out work/concordance
```

| Audit | What it checks |
|---|---|
| `placements` | Follow every registered start and report the surviving intervals and references at each destination. |
| [`calibrate`](FORMAT.md#matched-reassignment) | Keep measured links fixed and reassign whole sets of starting intervals among comparable historical people. Compare the resulting reach with the observed reach. |
| [`concordance`](FORMAT.md#dual-carrier-concordance) | Find modern pairs whose screened interval matches both historical people where their measured link overlaps it. Original genotypes are needed to distinguish matches on opposite chromosome copies. |

The `block` and `person` columns in `--blocks` define the groups used for
`calibrate`. Supply the same file to `concordance` for a matched check.

[`reconsider`](FORMAT.md#external-review) ranks unlinked historical pairs
with shared contacts and lists missing external checks. Replace the
example method with the study's methods and versions.

```sh
mkdir -p work
printf '%s\n' '{"example":{"version":"demo","modes":["all","transversions"]}}' > work/methods.json
python3 -B -m genetic_network reconsider "$panel" \
    --methods work/methods.json --out work/reconsider
```

The audits can read accepted returns with `--state`. Only `expand` and
`place` can issue requests with that option.

### Look for relatives through intermediaries

```sh
python3 -B -m genetic_network.pedigrees "$panel" --chains --out work/dated
```

The [dated pedigree search](PEDIGREES.md#search-through-several-people)
ranks missing comparisons along paths through other people. Use `--between`
to find an intermediary, `--trio` to compare family roles and dates, or
`--groups` with `--measurements` to compare disconnected groups.
If the collection includes pair reviews, [compare validation
thresholds](PEDIGREES.md#compare-validation-thresholds) to see which
routes remain when every step must pass the same checks.

### Find overlapping regions and changes of partner

For published windows in a registry, use
[`IntervalRelease`](INTERVALS.md#identify-people-and-measurements) to
read measured links separately from the candidates that led to them.
Its `screen` method returns the analysis index and the identity decisions.
For a replay, check the original study's roster and review rules against
both outputs. The default index admits only primary profiles with review
class `none`. Keep identity holds in force when applying the study's rules.

To find overlaps among measured links in a portable panel, run

```sh
python3 -B -m genetic_network.loci "$panel" --out work/loci
```

The [locus inventory](LOCI.md) lists groups whose pairwise comparisons
all support a common interval. Use `--region CHROM FIRST_BP LAST_BP` to
focus on a physical range. Add `--junctions MAX_GAP_CM` to find places
where a person's match with one partner overlaps or ends near the start
of a match with another.

For an overlap, pass the locus inventory and group ID to
[`genetic-kinship copies`](genetic_kinship/README.md#compare-local-chromosome-copies)
with the ordered marker observations. Compare the scores for sharing
one copy and for sharing opposite copies. To locate a change of partner,
use the [breakpoint review](BREAKPOINTS.md) to compare a switch with
a gap, an overlap or continued sharing.

### Search Y-chromosome and mitochondrial lineages

The [lineage search](LINEAGE_SEARCH.md) compares branches directly,
including people with no measured autosomal link. This example uses
the synthetic lineage files supplied with the checkout.

```sh
d=examples/lineages
python3 -B -m genetic_network.lineages "$d/east.jsonl" "$d/east-calls.jsonl" \
    --start P --backward --out work/paternal
```

To search across a panel or union, replace `--start P --backward` with
[`--sweep`](LINEAGE_SEARCH.md#sweep-all-pairs-across-a-panel-or-union)
and choose a fresh output directory. Use [`--projection`](LINEAGE_SEARCH.md#compare-names-on-another-reference-tree)
to compare labels on a reviewed reference tree. A shared branch alone
cannot establish relationship degree or age. For [family checks](LINEAGE_SEARCH.md#test-a-family)
and [cohort extraction](LINEAGE_SEARCH.md#extracting-a-standalone-cohort-from-a-merged-release),
keep the evidence bound to the correct panel digest.

To check an individual label, use the full tree for its reference version.
A tree restricted to projected observations can omit other branches.
In the example file, `Old` is an explicit alias for `Y1`.

```python
from genetic_network.lineages import read
from genetic_network.lineages.evidence import Tree

rows = read("examples/lineages/east-calls.jsonl")
trees = [Tree(row) for row in rows if row["kind"] == "tree"]
tree, = [t for t in trees if t.key == ("Y", "Example", "1")]
print(tree.path("Old"))
```

The path `['Y1', 'Y0']` starts at the named branch and ends at the root.
An empty path leaves the label unresolved. Keep suffixes and exclusions
with the reported label and compare each person's path when changing
readers. The same set of branches can describe different assignments.

## Compare family histories and chromosome copies

Before selecting people across panels, [check the registry's identity decisions](IDENTITY.md).
The check keeps repeated assays together across evaluation splits and
removes both endpoints of an identity hold from automatic searches and
frequency references.

Genetic Kinship needs [ordered marker observations](genetic_kinship/README.md#prepare-observations).
Pair scores and interval coordinates alone cannot reconstruct them.

| Command | Question |
|---|---|
| [`genetic-kinship path`](genetic_kinship/README.md#try-a-family-without-a-network) | Which histories fit an assumed parent–child path without a network? |
| [`genetic-kinship network`](genetic_kinship/README.md#use-a-discovery-panel) | Which histories fit a trio or a longer reviewed path in a Discovery panel? |
| [`genetic-kinship copies`](genetic_kinship/README.md#compare-local-chromosome-copies) | Which assignments of chromosome copies explain an overlap? |
| [`genetic-kinship breakpoints`](genetic_kinship/README.md#review-a-change-of-partner) | Does the evidence favor a change of partner, a gap, an overlap or continued sharing? |

For a trio, use the panel's [reviewed date file](PEDIGREES.md#which-years-can-fit-together)
with `genetic-kinship network --dates FILE`. Check which histories fit
the dates and family records before comparing their marker scores.
If a single history survives those constraints, the constraints alone
explain its rank. Where several survive, compare their scores across
marker selections and chromosome omissions. The [synthetic family studies](applications/complex_kinship/README.md)
and [paired comparison](applications/complex_kinship/fifth_relative/README.md)
illustrate how to [report close alternatives](genetic_kinship/README.md#read-an-uncertain-comparison).
For a supplied window, the experimental [local phase review](genetic_kinship/README.md#local-phase-review-experimental)
uses a NumPy-only Python API to compare a sharing boundary with a phase
switch. Its [model specification](genetic_kinship/PHASE_REVIEW_PLAN.md)
describes the assumptions and when to withhold an assignment.

Where a parent has gaps, the experimental [parental reconstruction interface](genetic_kinship/RECONSTRUCTION.md)
uses two contributors and the child's flanking observations to predict
the child's recorded allele. The [synthetic example](examples/reconstruct_parent.py)
shows how to hold the prediction targets fixed while varying which
markers inform the fit.

### Check what another relative adds

A parent paired with each of two children may lead to the same candidate
in both [interval searches](#find-a-third-person-from-a-shared-interval).
Where the parent's two chromosome copies are alike, both children
inherited the same allele. Repeating the search with the second child
adds little evidence there.

With reviewed parentage and reliable diploid calls, use the other
parent to resolve transmission separately from the scan. If a father
and child both carry A/C and the mother carries A/A, the father
transmitted C. Adding the mother to the scanner's list of carriers
would instead select A, the only allele all three could share.

1. Set minimum marker counts and accuracy requirements in advance.
   Hide a known parent and check predictions against that parent's
   homozygous calls. If this control fails, use the results only to
   diagnose the data.
2. In each window, count sites where the transmitting parent's copies
   differ. Of the sites the other parent resolves, keep those unused
   in either ranking. Count each position once across siblings and
   record how many the candidate covers.
3. Choose unrelated peers matched for population, period, assay and
   coverage. For each peer, compare how often the candidate and the
   peer match the predictions at sites called in both people.
   Report transversions separately.

The new predictions test only the regions they cover. Nearby markers
can remain linked to those used for ranking. Treat sparse windows as
inconclusive. A miss weighs against a lead only if controls show
adequate detection power under comparable conditions.

## Track independent measurements

Adding `--state` to `expand` or `place` records requests and reviewed
returns in a local SQLite register. Each register belongs to a specific
panel digest and measurement protocol. If either changes, use a new
register and keep the original for replay.

### Issue requests and review returns

```sh
mkdir -p work
panel=applications/jewish/update/outputs/panel.jsonl
python3 -B -m genetic_network expand "$panel" --state work/search.db --out work/requests
```

`work/requests/queue.tsv` identifies each pair, its assays and the
proposed interval. Requests remain pending until the study supplies a
[return file](FORMAT.md#returning-an-independent-measurement). Apply
that file to the register that issued the requests.

```sh
python3 -B -m genetic_network expand "$panel" --state work/search.db \
    --returns work/measurements.jsonl --out work/after-review
```

The study checks each tract on disjoint sets of reserved markers.
Only supported segments open new paths. Repeating an identical return
has no effect. A conflicting return aborts the transaction.

If calibration supports a different minimum tract length, set
`--min-tract-cm` when starting a new register and keep that setting
on subsequent runs. This changes Discovery's measurement protocol
and leaves Adaptive Kinship's stability criteria intact.

### Collect whole-pair surveys

One [whole-pair survey](FORMAT.md#whole-pair-files) can answer several
interval requests. Try an empty observation directory with a separate
practice register to see which files the study needs to supply.

```sh
mkdir -p work/observations
python3 -B -m genetic_network expand "$panel" --state work/practice.db \
    --observations work/observations --out work/initial
```

`pairs.tsv` names the expected files and `samples.tsv` lists the samples
to prepare. Rerun with a fresh output directory when files arrive.
Use `--rounds` for successive batches. Each round commits separately,
so a malformed file rolls back only its round.

Inspect `attempts.tsv` and `rounds.tsv` for progress. The program stops
when it runs out of comparisons (`exhausted`), needs more files (`waiting`)
or reaches the round limit (`budget`).

### Run a local measurement worker

To have Discovery launch a [trusted local worker](FORMAT.md#local-batch-workers),
supply `--observations` and put `--worker` last. Set `--limit` for the
batch size, `--rounds` for the batch count, `--max-pairs` for total pair
selections and `--seconds` for the worker time budget. Discovery passes
the batch directory to the worker and validates completed surveys before
publishing them in the observation directory.

The [direct measurement example](applications/jewish/measurement/README.md#reproducing-the-checks)
requires a separately prepared public marker cache. To check the search
without preparing that cache, use the [archived replay](applications/jewish/automation/README.md#reproduce-the-replay).

## Verify

Run the Discovery tests and archived replays from the source root.

```sh
python3 -B verify.py
```

This checks documentation links, network searches, measurement exchange,
matched reassignment and archived pedigree comparisons. Use `--source`
with a local `jewish-genetics` checkout to rebuild inputs from pinned revisions.
The [contributor guide](CONTRIBUTING.md#verification-before-opening-a-pr)
lists the numerical, source tool and GPU tests.

* [Design and acceptance tests](DESIGN.md), [public application](applications/jewish/README.md)
  and [updated survey](applications/jewish/update/README.md)
* [Proposed cluster inference](CLUSTER_INFERENCE.md), [archived lineage design](LINEAGES.md)
  and [open questions](NOTES.md)

## License

The code uses the [MIT License](LICENSE). Public datasets retain their
original terms and citation requirements.
