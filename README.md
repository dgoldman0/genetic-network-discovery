# Genetic Network Discovery

Genetic Network Discovery traces shared DNA segments through dated networks
of ancient and modern people. Researchers can follow a match across sites,
check which relatives fit the dates and choose pairs for further measurement.

## Choose a starting point

| What you have | Where to start | What you can learn |
|---|---|---|
| A portable `panel.jsonl` and optional evidence files | [Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md#search-a-reviewed-network) | Which paths fit the dates, where measured segments overlap, and how reported Y-chromosome or mitochondrial lineages compare |
| Aligned query profiles and a prepared historical reference | [Experimental profile scan](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md#scan-one-profile-or-a-group) | Which historical people match each profile, where the matches overlap and which measured links continue those intervals |
| A roster, packed genotypes and a genetic map | [Adaptive Kinship](https://github.com/dgoldman0/genetic-network-discovery/blob/main/adaptive_kinship/README.md) | Which pairs share more than expected for their background and whether the same interval recurs when marker selection changes |
| Ordered marker observations for a group of people | [Genetic Kinship](https://github.com/dgoldman0/genetic-network-discovery/blob/main/genetic_kinship/README.md) | Which family histories or assignments of chromosome copies best explain the observations together |
| A registry release and aligned public marker calls | [Local haplotype prediction](https://github.com/dgoldman0/genetic-network-discovery/blob/main/INTERVALS.md) | How to distinguish selected windows from regional candidates and compare predictions with a target block withheld |

Each package runs independently. The kinship tools can use pseudo-haploid
data, where only one allele is observed at each site, without phasing or
imputation. A screening lead can inform a pedigree review. Adding a network
link requires independent segment evidence.

## Try a network search

From a [source checkout](https://github.com/dgoldman0/genetic-network-discovery)
with Python 3.10 or later, search the bundled Erfurt and Tàrrega panel.
Discovery uses only the Python standard library.

```sh
panel=applications/jewish/update/outputs/panel.jsonl
python3 -B -m genetic_network expand "$panel"
python3 -B -m genetic_network.loci "$panel" --out work/intervals
```

`expand` previews which historical pairs to measure next. The locus search
indexes the measured intervals in `work/intervals/intervals.tsv` and lists
overlapping groups in `work/intervals/loci.tsv`. Choose a fresh output
directory for each run. Both commands leave the panel unchanged.

## Screen a large genotype panel

Use the [experimental global prescreen](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md#prescreen-a-large-archive)
to check for duplicate profiles and rank leads across an archive. Use
Adaptive Kinship to test whether a segment recurs and compare the pair
with others from similar backgrounds.

Both tools decode packed genotypes on the CPU and use NumPy by default.
Add `--count-backend cuda` for NVIDIA or `--count-backend rocm` for AMD
to count overlapping calls and mismatches on the GPU. Switching backends
preserves each screen's statistical model. For repeated reviews on an
unchanged panel, Adaptive Kinship can [reuse the fitted background](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md#manage-memory-and-reuse-results)
even when the list of nominated pairs changes.

The [screening guide](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md#choose-a-counting-backend)
explains how to limit GPU memory and choose a regional batch size.
The benchmarks for [Adaptive Kinship](https://github.com/dgoldman0/genetic-network-discovery/blob/main/adaptive_kinship/PERFORMANCE.md)
and the [global prescreen](https://github.com/dgoldman0/genetic-network-discovery/blob/main/tools/experimental/prescreen_benchmark/batching.md)
compare runtime, memory use and results across backends.

## Follow a family through the toolkit

The [research workflow](https://github.com/dgoldman0/genetic-network-discovery/blob/main/RESEARCH_WORKFLOW.md)
follows a synthetic family from pair screening through a network search
to a joint fit. It shows how the original marker observations can
distinguish histories that fit the pairwise evidence equally well.

On Linux with `gcc` and `g++` (C++17), run these commands from the checkout
in a fresh Python environment.

```sh
python3 -m pip install . ./adaptive_kinship ./genetic_kinship
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B examples/research_workflow.py work/trio
```

## Documentation and public data

* The [toolkit guide](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md)
  covers individual installs, commands, measurement registers and verification.
  The [release guide](https://github.com/dgoldman0/genetic-network-discovery/blob/main/RELEASE.md)
  lists the wheels and source distributions.
* [Scope](https://github.com/dgoldman0/genetic-network-discovery/blob/main/SCOPE.md)
  explains how the packages fit alongside read processing, imputation and
  specialist kinship tools. The [experimental helpers](https://github.com/dgoldman0/genetic-network-discovery/blob/main/tools/experimental/README.md)
  prepare public archives, select cohorts and screen large collections.
* The [panel and measurement format](https://github.com/dgoldman0/genetic-network-discovery/blob/main/FORMAT.md)
  describes how to exchange reviewed evidence. The
  [public network collection](https://github.com/dgoldman0/genetic-networks)
  provides versioned panels. The [companion studies](https://github.com/dgoldman0/adna-cross-site-kinship)
  document empirical checks and calibration.

The code uses the [MIT License](https://github.com/dgoldman0/genetic-network-discovery/blob/main/LICENSE).
Public datasets retain their original terms and citation requirements.
