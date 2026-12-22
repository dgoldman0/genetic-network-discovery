# Genetic Network Discovery

Use the toolkit to find people who share stretches of DNA, follow a
chromosome segment through a network, and compare possible explanations
for the matches. You can start with a published network or prepare
observations from a study of your own.

| Package | What it does | What you supply |
|---|---|---|
| Genetic Network Discovery | Follows measured segments, finds shared contacts and searches chromosome intervals, family records and lineages | A network panel and optional evidence files |
| Adaptive Kinship | Screens pairs against a population background and repeats the comparison with different markers | A genotype panel, roster and marker map |
| Genetic Kinship | Compares local chromosome copies and family histories, including changes in matching partners | Ordered marker observations and, for network queries, a matching panel |

## Try a chromosome search

From a [source checkout](https://github.com/dgoldman0/genetic-network-discovery)
with Python 3.10 or later, run the example below. It uses only the
standard library and a bundled public panel from Erfurt and Tàrrega.

```sh
python3 -B -m genetic_network.loci applications/jewish/update/outputs/panel.jsonl \
    --junctions 2 --out work/intervals
```

The search finds 139 measured intervals. In `loci.tsv`, three people
have matches on all three pairs at the same position on chromosome 10.
In `junctions.tsv`, two other comparisons show a change of partner.
The search includes overlaps and gaps of up to two centimorgans.
Use a fresh output directory each time.

A change of partner can reflect a short gap, overlapping matches or
different parental copies. The [breakpoint review](https://github.com/dgoldman0/genetic-network-discovery/blob/main/BREAKPOINTS.md)
uses the original markers to compare these explanations. It leaves
the network unchanged and assigns no crossover or ancestral date.

## Install and explore

Install Discovery alone with `python3 -m pip install .` from the repository
root. For all three packages, use a fresh Python environment on Linux
with `gcc` and a C++17 compiler named `g++`.

```sh
python3 -m pip install . ./adaptive_kinship ./genetic_kinship
python3 -B examples/breakpoint_review.py work/partners
```

The [toolkit guide](https://github.com/dgoldman0/genetic-network-discovery/blob/main/GUIDE.md)
covers individual installations, examples, input formats and verification.
For a larger study, choose a panel and its matching evidence files from
the [public network collection](https://github.com/dgoldman0/genetic-networks).

The software uses the MIT license. Public datasets retain their original
terms and citation requirements.
