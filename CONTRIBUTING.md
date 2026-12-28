# Contributing to Genetic Network Discovery

Maintenance is best-effort. Independent forks and adaptations are welcome under the [MIT License](LICENSE).

## What belongs in the toolkit

Before adding a feature, answer three questions in the change description.

1. What operation could another researcher use with independent inputs?
   Describe the inputs and outputs without relying on a particular cohort,
   repository layout or published result.
2. Which decisions belong to the study? Let callers supply those choices.
   For example, the toolkit can rank candidates by available peer counts.
   A minimum chosen after inspecting one cohort belongs in that study's
   configuration. A new shared default needs a reason that applies across studies.
3. How does a small synthetic test demonstrate the behavior without a study
   checkout, archived results or a particular public panel?

Apply this test to all three packages, source tools, examples, tests,
documentation and release checks. When a request combines a method and a
study, contribute the reusable method and its independent test here. Keep
the study design, data preparation, cohort selection, calibration, analysis,
results and historical replays in the study repository. This division also
applies to research on simulated families.

`applications/` is a frozen archive pending migration. Preserve existing
replays and their pinned inputs. Add no projects, follow-ups or new
dependencies on the archive anywhere in this repository.

## Scope and Architecture

- **Stdlib-only core (`genetic_network/`):** Keep the core package domain-agnostic and free of third-party runtime dependencies (`Python >= 3.10`, standard library only, matching [`pyproject.toml`](pyproject.toml)).
- **Public data only:** Include only strictly public datasets cited by accession/DOI with SHA-256 provenance. Never commit personal or private genomes, local SQLite work registers (`work/`), or host-specific file paths.

The separately installable [Genetic Kinship](genetic_kinship/README.md)
package owns numerical pedigree fits, the C++ recursions and synthetic
controls. Keep the network adapter in `genetic_kinship/network.py`. The
numerical code must run without Discovery or a study checkout. Keep sample
selection, archive decoding and empirical calibration in the measurement study.

[Adaptive Kinship](adaptive_kinship/README.md) owns the pairwise screen,
regional adjustment, marker repeats, matched backgrounds, read summaries
and pairwise pedigree model. Keep it independent of the other packages.
Studies prepare the public inputs and own their control lists, published
relationships, calibration and historical replays. A screen by itself
cannot supply the independent observations required for Discovery links.

## Schema and Compatibility

- Follow [`FORMAT.md`](FORMAT.md) and [`PEDIGREES.md`](PEDIGREES.md) for JSONL panel records, optional pedigree evidence files, and read-only CLI behavior.
- Preserve canonical JSONL digest stability and backwards-compatible reading of `schema: 1` panels. Any format change in [`genetic_network/model.py`](genetic_network/model.py) should note compatibility with downstream readers (such as `genetic-networks/schema_v1.py`).
- Keep read-only commands (`placements`, `calibrate`, `concordance`, `reconsider`, `genetic_network.pedigrees`, `genetic_network.loci`, `genetic_network.lineages`) strictly free of side effects on panels or SQLite state files.

## Verification Before Opening a PR

Run from the repository root with Python 3.10+:

```sh
python3 -B verify.py
```

For changes across packages or to shared readers, run all four suites and
the archived replays from the checkout with the numerical dependencies
and compilers described below. Hardware checks still require explicit opt-in.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py --all
```

The [scope checks](tests/test_scope.py) reject additions and edits to
`applications/` and new direct Python imports or literal paths into it.
Reviewers check the scientific choices and whether a change belongs in a
study even when it has no dependency on the archive.

For Kinship changes also run the numerical and interface tests with NumPy,
g++ and both packages available from the checkout.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m unittest discover -s genetic_kinship/tests
```

For Adaptive Kinship use NumPy, SciPy, gcc and g++. After reviewing edits
to Python or native sources, regenerate the implementation manifest and
inspect its diff. The digest separates background checkpoints by code
version. Changes to tests and documentation leave the digest unchanged.

```sh
python3 -B adaptive_kinship/__init__.py > adaptive_kinship/implementation.tsv
OPENBLAS_NUM_THREADS=1 python3 -B -m unittest discover -s adaptive_kinship/tests
```

The shared GPU sources in `adaptive_kinship/gpu*` include the kernel in
`gpu_counts.hip`. For hardware checks, set `ADAPTIVE_TEST_CUDA=1` or
`ADAPTIVE_TEST_ROCM=1` for the Adaptive Kinship suite, and
`PRESCREEN_TEST_CUDA=1` or `PRESCREEN_TEST_ROCM=1` for the source tool
suite. The two callers use different genotype encodings.

Check the three distributions with `python3 -m pip install .`,
`python3 -m pip install ./genetic_kinship` and
`python3 -m pip install ./adaptive_kinship` in separate clean environments.
The [standalone example](genetic_kinship/README.md#try-a-family-without-a-network)
must work with only Kinship installed. For changes to the network adapter
also check the combined installation.

With all three packages installed, run the example in the
[research workflow](RESEARCH_WORKFLOW.md) from the repository root.
The combined build also runs it outside the checkout. Keep the guide's
worked results and the example's checks in agreement.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -B examples/research_workflow.py work/trio
```

For the [source tools](tools/README.md), keep the documented command
paths, defaults and file formats covered by tests. Keep the scripts under
`tools/experimental/` as compatibility entry points. Add reusable
implementations under `tools/`. The release builder checks that the tools
stay outside all wheels. Run the tool tests with

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m unittest discover -s tools/experimental -v
```

To reproduce the archived public panel from its pinned study revision, run
the optional source check.

```sh
python3 -B verify.py --source /path/to/source-study
```

## Build a combined release

Keep each distribution version consistent with its command and update
optional dependency ranges as needed. Preserve the archived
[simulation inputs](applications/complex_kinship/registered/README.md)
and measured panel digests. All three wheels must install independently.
Check that the Discovery and Genetic Kinship extras select each other
from the local distributions.

Use a Linux build environment with Python 3.10 or later, pip 22.3 or later,
`venv`, `gcc`, `g++`, NumPy and SciPy. Run the checks above. The following command packages
the committed Git revision at `HEAD`. Uncommitted files and local work
directories stay outside the archive.

```sh
python3 -m pip install 'build>=1.2' 'setuptools>=77.0.3' wheel
python3 -B tools/build_release.py
```

The builder reads a Git snapshot, creates a source distribution for each
package, builds all three wheels from their source distributions, then
exercises six clean installations outside the checkout. The tests cover
each package alone, both optional dependencies and all three together.
By default pip downloads compatible NumPy and SciPy wheels to temporary
storage. For offline builds supply `--wheelhouse DIR` with those wheels. The archive
excludes build tools and third-party binaries.

The default output directory is `dist/`. Use `--out DIR` to preserve an
earlier build or check a second build against it. The zip contains the
Git revision, versions, file checksums, all wheels, source distributions
and the tracked source tree. The adjacent `.zip.sha256` checks the complete
archive. Build and publication are separate operations.
