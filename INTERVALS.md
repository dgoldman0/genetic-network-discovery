# From a public interval to a masked allele prediction

A measured segment can sit inside a longer candidate from the screen that
selected it. Both records describe the same comparison. A study can use
the broad span to choose where to look while keeping the measurement's
original bounds for a separate check. The selection itself supplies no
independent confirmation.

## Identify people and measurements

Use a canonical registry with `maps.tsv`, merged relationships, pair
reviews and the `regional-intervals-v1` companion. Supply the expected
SHA-256 of `checksums.tsv` separately. The graph digest alone cannot
identify the review history.

```python
from genetic_network.intervals import IntervalRelease

source = IntervalRelease(folder, collection=expected_collection)
index, identity = source.screen(roster)
regional = list(source.regional(index, map_id=marker_map))
extra = list(source.measured(index, additional_only=True))
```

Each roster row supplies `genetic_id`, `master_id` and `role`. The
[identity screen](IDENTITY.md) excludes both endpoints of a hold,
reserved profiles, dropped assays and repeated people. The returned
`identity.reasons` describes that step. Use `index` for analysis. It
maps genetic identifiers to the original row numbers after also requiring
`PRIMARY` and the study's review classes. The complete graph, relationship
table and raw regional records can constrain a split even for people
outside the analytic sample.

| Review class | Source annotation | Use |
|---|---|---|
| `none` | Exactly `none` | Default |
| `pass` | Exactly `Pass` or `MERGE_PASS` | Add explicitly with `reviews=("none", "pass")` |
| `lineage_unknown` | Only `mt_unknown` or `X_unknown`, or both | Separate sensitivity analysis for autosomes |
| `damage_unknown` | `damage_unknown` alone or with those lineage tags | Requires a separate damage and assay assessment |
| `other` | Any other text, including warnings, provisional passes, identity notes and mixed warning labels | Excluded from automatic selection |

The reader verifies the file digests, declared maps and regional counts.
It matches the selected measurement by reference, both endpoints,
network, map, physical span and genetic span. The regional record keeps
the measured window under `selected.span` and the original candidates
under `intervals`. Preserve each candidate's support, including
`baseline_only` when the source lacks the individual draws for replay.

`measured(index)` returns eligible historical links with their source
network, map, pair status and validation tier. `additional_only=True`
omits links already referenced by regional records. A further link
can still involve the same people, markers or source analysis. Inspect
[the review and its scope](PAIR_VALIDATION.md) before deciding which
measurements can enter a study. No option changes a published link.

## Select markers across maps

Use `measurement.span_on(marker_map)` for genetic coordinates on the
same map. A mismatched map raises an error. To inspect the physical
locus on another map of the same genome build, prepare a chromosome
axis in ascending base-pair order and retain its original column indices.

```python
from genetic_network.intervals import MarkerAxis

axis = MarkerAxis(build, marker_map, chrom, positions_bp)
selected_columns = original_columns[axis.within(measurement)]
```

The slice includes both endpoints and can be empty. An empty slice
leaves support unknown. Keep the measurement, target map and marker
digest together. The slice identifies physical positions only. Use
the target marker table for its centimorgan coordinates. The original
map, evidence type and degree of phasing remain properties of the source.

## Estimate local patterns in a separate sample

The numerical packages work independently from anonymous arrays.
The calling study must separate people and families, define the marker
blocks, choose controls and freeze its evaluation before scoring.

* `adaptive_kinship.packed.load_packed_panel(folder, pins)` returns
  read-only bytes, the roster and transversion coordinates with original
  column indices. Supply `bytes` and `sha256` for each of `panel.tsv`,
  `markers.snp` and `panel.npz`. The map excludes chromosome 6 at
  25–35 Mb and chromosome 8 at 7–13 Mb. `unpack_dosage(packed, rows, cols)`
  reads the requested subset without estimating frequencies on test rows.
* `adaptive_kinship.baselines.fit_loco_pca_suite(packed, tv_map, ref_rows, chroms)`
  estimates ancestry components from reference people, excluding each
  target chromosome in turn. `project_pca_ridge` returns coordinates and
  coverage. Zero coverage supplies no ancestry estimate. Fit
  `fit_logistic_ridge` on calibration rows. `build_pc_strata` and
  `permute_within_strata` support matched controls when the study design
  permits exchanges within those groups.

For an experimental local comparison, supply contributor and target
matrices in identical marker order. The model uses codes 0 and 2 as
single-allele observations. Heterozygotes (1) and missing calls (3)
contribute no allele evidence to this fit. Use
[external reference estimates](genetic_kinship/RECONSTRUCTION.md)
for the mean and variance vectors, a Boolean rare-marker mask and
sorted integer blocks numbered from zero.

```python
from genetic_kinship.reconstruction.haplotype import (
    fit_multicopy_cluster, score_multicopy_cluster, loo_multicopy_alleles,
)

markers = block, n_blocks, mean, variance, rare
fit = fit_multicopy_cluster(donors, *markers)
scores = score_multicopy_cluster(fit, donors, targets, *markers)
predictions = loo_multicopy_alleles(fit, donors, targets, *markers)
```

The fit compares up to four components by default. A penalized
leave-one-contributor-out score selects among partitions proposed
using the fitting group. Components describe alternative local patterns.
Their count cannot establish how many ancestral lineages existed.
Check `scores["n_obs"]` before using a score.

For each target block, `multicopy_loo` weights components using the
remaining target blocks. `max_pair_loo` selects one donor the same way.
An optional `alternate_profiles` matrix supplies a second prediction
per component and marker, returned as `alternate_loo` using the same
weights. Estimate those profiles independently of the targets. A
block left out of prediction may still have influenced the original
screen. Keep retrieval of screen labels separate from accuracy on
observed alleles and independent evidence for transmission.
