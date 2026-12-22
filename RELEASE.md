# Genetic Network Discovery 0.8.1, Genetic Kinship 0.2.2 and Adaptive Kinship 0.1.0

Discovery 0.8.1 adds a read-only chromosome inventory. See `LOCI.md`
in the source tree for the interface and worked example.
Genetic Kinship 0.2.2 can compare local copies in up to four people,
including a recorded parent and child. Both tools export evidence for
review. Adaptive Kinship retains its existing screening thresholds.

Discovery 0.8.0 adds a read-only search for Y and mitochondrial lineages.
It can find people who share a reported branch even when neither has a
measured autosomal segment. A separate trio review shows which family
histories require a particular line of transmission. A shared branch
alone gives no relationship degree or date of common ancestry.

Genetic Kinship 0.2.1 adds an optional [unordered trio comparison](genetic_kinship/README.md#when-any-of-the-three-people-could-be-in-the-middle).
It scores 152 distinct family trees on the same observations when the
middle person is unknown. Ordered fits retain their original templates.

## Install the toolkit

Use Python 3.10 or later. The combined installation needs Linux, NumPy
1.23 or later, SciPy 1.9 or later, `gcc` and a C++17 compiler named
`g++`. Pip installs the Python dependencies. The numerical wheels
include native sources and compile them in temporary storage at run time.

From the extracted archive directory, verify the files and install all three
local wheels in a new environment.

```sh
sha256sum -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install packages/genetic_network_discovery-0.8.1-py3-none-any.whl \
    packages/genetic_kinship-0.2.2-py3-none-any.whl \
    packages/adaptive_kinship-0.1.0-py3-none-any.whl
python3 -m pip check
genetic-network --version
genetic-network-pedigrees --version
genetic-network-lineages --version
genetic-network-loci --version
genetic-kinship --version
adaptive-kinship --version
```

To use a single package, pass only its wheel to pip. Discovery alone runs
with the Python standard library. To install all three offline, place NumPy
and SciPy wheels compatible with your Python and platform in a separate directory
and add `--no-index --find-links /path/to/dependencies` to the pip install
command. The archive contains the three project distributions. The
installation environment supplies the third-party binaries.

For a source checkout, run `python3 -m pip install . ./genetic_kinship ./adaptive_kinship`
at the repository root. The optional `network` dependency in this Kinship
build accepts Discovery 0.6, 0.7 and 0.8 for existing pedigree fits.
Use Discovery 0.8.1 for the chromosome inventory and its locus IDs.

## Compare local chromosome copies

The two-package example follows a synthetic quartet from an interval
screen through a family comparison on both sides of a gap.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B source/examples/locus_review.py work/locus-demo
```

Both marker classes favor sharing on the left and an alternative on
the right. The demonstration writes only to a new report directory.

## Follow a pair screen through a network search and a family fit

After installing all three wheels, run the following command from the
extracted archive directory. Use a new output folder.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -B source/examples/research_workflow.py work/trio
```

The example follows three synthetic people through all three packages.
See `source/RESEARCH_WORKFLOW.md` for the review decisions and the
results of comparing the pairwise and joint explanations.

## Screen a synthetic panel

From the extracted archive directory, create a 32-person panel and test
whether repeated marker selections support the same segment.

```sh
python3 source/adaptive_kinship/tests/synthetic_panel.py demo
OPENBLAS_NUM_THREADS=1 adaptive-kinship stability --roster demo/panel.tsv \
    --archive demo/panel.npz --snp demo/markers.snp --out stability
```

In `stability/pairs.tsv`, S00 and S01 have stable segment support.
S02 and S03 remain a genome-wide lead. S04 and S05 require identity
review. See `source/adaptive_kinship/README.md` for input formats,
checkpoint use and background comparisons. The three commands leave
Discovery registers unchanged.

## Try the lineage search

From the extracted archive directory, run the following synthetic examples
with Discovery alone or with all three packages installed.

```sh
d=source/examples/lineages
genetic-network-lineages "$d/east.jsonl" "$d/east-calls.jsonl" \
    --start P --backward --out paternal
genetic-network-lineages "$d/west.jsonl" "$d/west-calls.jsonl" \
    --trio A B C --evidence "$d/west-family.jsonl" --out family
```

In `paternal/groups.tsv`, A and D share participant P's Y branch.
The supplied tree identifies D's older branch name as an alias.
In the family example, sons A and C share their mother's mitochondrial
branch under either sibling history. Their different Y branches challenge
the shared-father history. The maternal half-sibling history remains open.
See `family/models.tsv` for the alternatives and `family/transmissions.tsv`
for each pair's evidence.

The guide in `source/LINEAGE_SEARCH.md` describes the Python interface,
observation format, reviewed trees, identity holds and two-panel example.
The new command reads a separate file bound to the panel digest and keeps
the sources of each observation visible across merges.

## Search a network and compare family histories

From the extracted archive, run two searches on the public Erfurt and
Tàrrega panel. The first previews placement from one participant. The
second ranks historical pairs through at most two intermediaries and
writes tables to a fresh directory.

```sh
panel=source/applications/jewish/update/outputs/panel.jsonl
genetic-network place "$panel" B0010
genetic-network-pedigrees "$panel" --chains --out review
```

The placement preview reports five origins and five routes. The dated
search keeps genetic overlap and calendar compatibility separate. For
a complete synthetic family example, follow “Try a family without a
network” in `source/genetic_kinship/README.md`. For a panel-bound fit,
`genetic-kinship network` checks the panel digest, sample order, assays
and identity holds against the supplied observations and family records.

Kinship fits ordered autosomal observations from three to six people.
The network adapter can compare 70 three-person histories and check a
reviewed parent–child path. The lineage review uses those same trio
templates and reports its findings separately from autosomal scores.
The experimental four- and five-person comparisons in
`source/applications/complex_kinship/` use simulated DNA.

## Compatibility and evidence

The panel schema stays at 1. Panel digests, existing register bindings,
measurement exchange, thresholds and placement priorities remain unchanged.
A register continues to belong to one panel digest. Keep the same panel
when resuming pending work. Installing or running Kinship cannot add a link
or issue a network request.

The [backward search comparison](https://github.com/dgoldman0/adna-cross-site-kinship/tree/4f9a783bc6b0436f9ee9f1be7d7a84d3b447c447/19_backward_snowball)
recovered 1,094 participant–burial pairs with the experimental ordering
against 1,100 at baseline. After the local Pacific reference check, the
counts were 31 and 25. The gains involved one connected group at Erfurt,
and neither ranking recovered a wholly earlier burial under that check.
Partner substitution and parental reconstruction remain research procedures.
This release keeps them outside automatic search. The proposed cluster-wide
solver also remains separate from the supplied pedigree fits.

## Contents and verification

`SOURCE.txt` records the Git revision and all three package versions.
`packages/` contains wheels and source distributions. `source/` contains
the matching repository snapshot with documentation, tests, synthetic
examples and public replay files. The source distribution of each
installable package is smaller than the full repository snapshot.
From `source/`, run `python3 -B verify.py` for the archived searches and
pedigree studies. See `CONTRIBUTING.md` for the numerical and installation
checks. The code is MIT licensed. Public datasets retain their upstream
terms and citation requirements.
