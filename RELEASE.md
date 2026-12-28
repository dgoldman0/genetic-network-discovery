# Genetic Network Discovery 0.8.5, Genetic Kinship 0.2.5 and Adaptive Kinship 0.4.1

The toolkit now exposes the local prediction methods used in Genetic
Pattern Atlas. Discovery checks which measured links have a corresponding
regional screen. Genetic Kinship fits experimental haplotype mixtures
and predicts target alleles one block at a time. Adaptive Kinship provides
random access to packed markers, chromosome-specific ancestry controls
and ridge logistic regression. See `source/INTERVALS.md` in the archive.
The command defaults and network format are unchanged. The new Adaptive
Kinship implementation digest requires fresh background checkpoints.

Discovery can [annotate and filter pedigree paths](PEDIGREES.md#compare-validation-thresholds)
using a separate file of pair reviews. The search applies the threshold
before finding routes and keeps previously observed comparisons out of
the candidate list. Without the file, the commands and exports are unchanged.

For studies that count people across panels, Discovery can now check the
registry's identity decisions before a search. Its Python interface counts
each representative once and withholds both members of an unresolved pair
from paths, family roles and frequency references.

Genetic Kinship adds an experimental Python interface for reconstructing
a parent's two chromosome copies. It keeps the original common-marker
model as the default. A study can use rarer markers to infer sharing,
predict additional observations or do both. The synthetic example in
`source/examples/reconstruct_parent.py` runs with NumPy alone.

Adaptive Kinship fits the global population background in smaller working
arrays and uses a checked iterative eigensolver for large tree splits.
All four commands can reuse a global fit with `--fit-cache` on an unchanged
panel. First-degree review ranks peers for the nominated people while
retaining the full donor pool. Existing moments files remain compatible.
Use a fresh fit cache and background checkpoints with this implementation.

The CPU remains the default for counting. NVIDIA CUDA and AMD ROCm
are optional. Regional screens process pairs in batches and retain
window corrections for segment review. The experimental first-degree
report compares full siblings with a parent and child under different
marker selections, error assumptions and externally supplied runs of
homozygosity. The screening thresholds and family masking rules are
unchanged. The global fit can differ in floating-point arithmetic from
earlier direct solves. Replay requires the original implementation.

## Install the toolkit

Use Python 3.10 or later. The combined installation needs Linux, NumPy
1.23 or later, SciPy 1.9 or later, `gcc`, and `g++` (C++17). Pip installs
the Python dependencies. The numerical wheels include native sources and
compile them in temporary storage at run time.

From the extracted archive directory, verify the files and install all three
local wheels in a new environment.

```sh
sha256sum -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install packages/genetic_network_discovery-0.8.5-py3-none-any.whl \
    packages/genetic_kinship-0.2.5-py3-none-any.whl \
    packages/adaptive_kinship-0.4.1-py3-none-any.whl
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
at the repository root. The `network` and `kinship` extras select
versions with registry checks and parental reconstruction. The numerical
array interfaces still work without Discovery.

## Review two first-degree pairs

From the extracted archive root, generate a synthetic family and compare
the two possible histories for each pair.

```sh
python3 -B source/adaptive_kinship/tests/synthetic_panel.py --family family
OPENBLAS_NUM_THREADS=1 adaptive-kinship first-degree \
    --roster family/panel.tsv --archive family/panel.npz --snp family/markers.snp \
    --pair S08 S10 --pair S10 S11 --out review
```

In `review/summary.tsv`, both marker sets favor a parent and child for S08
and S10 (negative `delta`) and siblings for S10 and S11 (positive `delta`).
The probabilities in `review/profile.tsv` assume full siblings for both
pairs. They give experimental estimates of local sharing. The command
does not assign a pedigree or call segments.

<!-- end quick start -->

## Worked examples from the archive

Run any of the following commands from the extracted archive directory in a
fresh output folder (`work/...`). Each leaves packaged panels and work
registers unchanged.

| Workflow | Command from archive root | Guide |
|---|---|---|
| End-to-end synthetic trio across all three packages | `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B source/examples/research_workflow.py work/trio` | `source/RESEARCH_WORKFLOW.md` |
| Pairwise stability screen (32-person synthetic panel) | `python3 source/adaptive_kinship/tests/synthetic_panel.py demo && OPENBLAS_NUM_THREADS=1 adaptive-kinship stability --roster demo/panel.tsv --archive demo/panel.npz --snp demo/markers.snp --out work/stability` | `source/adaptive_kinship/README.md` |
| Network placement preview and dated multi-hop search (public Erfurt & Tàrrega panel) | `panel=source/applications/jewish/update/outputs/panel.jsonl && genetic-network place "$panel" B0010 && genetic-network-pedigrees "$panel" --chains --out work/review` | `source/GUIDE.md`, `source/PEDIGREES.md` |
| Y/mtDNA branch search and family transmission review | `d=source/examples/lineages && genetic-network-lineages "$d/east.jsonl" "$d/east-calls.jsonl" --start P --backward --out work/paternal && genetic-network-lineages "$d/west.jsonl" "$d/west-calls.jsonl" --trio A B C --evidence "$d/west-family.jsonl" --out work/family` | `source/LINEAGE_SEARCH.md` |
| Local chromosome-copy comparison across a split quartet | `OPENBLAS_NUM_THREADS=1 python3 -B source/examples/locus_review.py work/locus-demo` | `source/LOCI.md` |
| Partner-switch junction and carrier-flank review | `OPENBLAS_NUM_THREADS=1 python3 -B source/examples/breakpoint_review.py work/partners` | `source/BREAKPOINTS.md` |

For standalone and panel-bound multi-person family fits (`genetic-kinship path`
and `genetic-kinship network`), see `source/genetic_kinship/README.md`. The
experimental four- and five-person simulations under
`source/applications/complex_kinship/` use synthetic DNA.

## Compatibility and evidence

The panel schema stays at 1. Panel digests, existing register bindings,
measurement exchange, thresholds and placement priorities remain unchanged.
A register continues to belong to one panel digest. Keep the same panel
when resuming pending work. Installing or running Kinship cannot add a link
or issue a network request.

Adaptive Kinship records a new implementation digest with this release.
Use the original package version to replay older results. Start a fresh
background checkpoint directory when upgrading.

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
