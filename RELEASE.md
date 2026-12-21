# Genetic Network Discovery 0.7.0 with Genetic Kinship 0.2.0

This release brings the network search and the family calculations together
in one download. Discovery finds comparisons to investigate. Kinship can
then use a panel and separately prepared marker observations to compare
inheritance histories. The same numerical package also works independently
when a researcher supplies the ordering of relatives.

## Install the toolkit

Use Python 3.10 or later. The combined installation needs Linux, NumPy
1.23 or later and a C++17 compiler named `g++`. Pip installs NumPy as
needed. The Kinship wheel contains the C++ source and compiles the
calculation in temporary storage when a fit runs.

From the extracted archive directory, verify the files and install both
local wheels in a new environment.

```sh
sha256sum -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install packages/genetic_network_discovery-0.7.0-py3-none-any.whl \
    packages/genetic_kinship-0.2.0-py3-none-any.whl
python3 -m pip check
genetic-network --version
genetic-network-pedigrees --version
genetic-kinship --version
```

To use a single package, pass only its wheel to pip. Discovery alone runs
with the Python standard library. To install both offline, place a NumPy
wheel compatible with your Python and platform in a separate directory
and add `--no-index --find-links /path/to/dependencies` to the pip install
command. The archive ships the two project distributions. It leaves the
choice of NumPy binary to the installation environment.

For a source checkout, run `python3 -m pip install '.[kinship]' ./genetic_kinship`
at the repository root. With both packages available on a local package
index, either `genetic-network-discovery[kinship]==0.7.0` or
`genetic-kinship[network]==0.2.0` selects both components. The Kinship
network adapter also accepts Discovery 0.6.

## Try the installed commands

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

## What changed

* **Installation.** The new Discovery `kinship` extra brings in the
  numerical package. The Kinship `network` extra supports both Discovery
  0.6 and 0.7. All three installed commands report their version.
* **Family review.** The numerical package fits three to six observed
  people. It selects transversions before spacing them independently
  of the all-marker comparison. The network adapter can compare 70
  three-person histories and check a reviewed parent–child path.
* **Experimental Python interface.** `genetic_kinship.experimental.Comparison`
  compares explicit histories, including repeated ancestors.
  `genetic_kinship.reporting.assess` shows alternatives within two natural
  log units, disagreements between marker selections and changes after
  omitting individual chromosomes. Only a single stable history receives
  a preference. Every result remains for review. The four- and five-person
  experiments in `source/applications/complex_kinship/` use simulated DNA.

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

`SOURCE.txt` records the Git revision and both package versions.
`packages/` contains wheels and source distributions. `source/` contains
the matching repository snapshot with documentation, tests, synthetic
examples and public replay files. The source distribution of each
installable package is smaller than the full repository snapshot.
From `source/`, run `python3 -B verify.py` for the archived searches and
pedigree studies. See `CONTRIBUTING.md` for the numerical and installation
checks. The code is MIT licensed. Public datasets retain their upstream
terms and citation requirements.
