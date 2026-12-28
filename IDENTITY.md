# Count a person once across assays and paths

Two records under review can both have measured links to the same
neighbor. Blocking the link between the two still leaves the neighbor
with two apparent sources of support. A second problem arises when one
assay supplies a prediction and another assay of the same person supplies
the answer.

Use `genetic_network.identity.Registry` before choosing contributors,
building a frequency reference or dividing people between fitting and
evaluation. Discovery reads the identity decisions of a
[canonical registry](https://github.com/dgoldman0/genetic-networks/blob/54269ddeeae25526fe0505a2d7bea7450c0b0098/OPERATIONS.md).
The registry publisher decides which records represent one person and
which pairs still need review. Matching names, specimen numbers or
neighbors alone cannot resolve an identity.

## Read the collection once

Supply the release directory and the expected SHA-256 of its
`checksums.tsv` from the study plan. The collection identifies the
review files as well as the graph. Two collections can carry the same
graph with different reviews.

```python
from genetic_network.identity import Registry
from genetic_network.pedigrees.chains import shortest

registry = Registry(folder, collection=collection_digest)
print(registry.collection, registry.release)  # inventory and graph digests
print(len(registry.layer.holds), len(registry.held), len(registry.dropped))
paths = shortest(registry.layer, endpoints=(left_id, right_id))
```

The reader checks the following inputs against the inventory.

| Input | Admission rule |
|---|---|
| `merged.jsonl` and `identities.tsv` | Require one master identifier per person and an exact match on identifier, master identifier, assay and panel memberships for every cross-panel row. Reserved people remain excluded. |
| Each listed `context/<panel>/duplicate_clusters.tsv` | Only the source representative can supply observations. A cluster number belongs to its source panel. Keep the mapping from each dropped assay to its representative for checking splits. |
| `context/merged/pedigrees.jsonl` and `context/merged/validation.jsonl` | Verify the complete reviews against the graph and family evidence. Withhold both endpoints of every identity hold across all panels, even if only one appears in a particular study. |

An unresolved hold leaves the two identities distinct. The filtered
`registry.layer` omits both people and their incident edges before path
search. The original records remain available in the source files and
`registry.layer.panel` still describes the full graph. Use the filtered
layer for inference. For other panel formats,
`Layer(panel, records, exclude_held=True)` applies the endpoint exclusion
to the supplied pedigree evidence alone. Ordinary searches retain the
existing pair-level rule.

## Select observations before reading marker calls

Each row in `profiles` and `roles` is a pair of genetic and master
identifiers in that order. Use the full list of roles for the case,
including the child whose central observations will be withheld. Supply
other excluded master identifiers, such as those of connected relatives
and people in other test families, from the study design.

```python
from collections import Counter

registry.check_splits(calibration_ids, evaluation_ids)  # genetic identifiers
selection = registry.screen(profiles, roles=roles, excluded=excluded_masters)
print(Counter(selection.reasons), len(selection.indices))
```

Check splits on all genetic identifiers, including dropped assays, before
selecting a representative within each group. A representative and a
dropped assay on opposite sides cause an error. This check concerns
identity. The study must also keep related groups together where required.

`registry.require_roles(roles)` rejects unknown, conflicting, repeated,
held, reserved or dropped people. It returns the distinct master
identifiers to exclude from other inputs. `screen` runs this check,
then labels each roster row `keep`, `held`, `reserved`, `dropped`,
`excluded` or `repeat`. A missing or conflicting registry match stops
selection. A dropped assay stays out even when its representative is
absent. Repeated paths to the same eligible observation count once.

Use `selection.indices` to load the retained rows in order. For a dosage
matrix already aligned with the roster, the optional Genetic Kinship
adapter checks that repeated rows of a retained assay have identical
calls before counting them.

```python
from genetic_kinship.network import screened_reference_counts

counts, selection = screened_reference_counts(
    registry, profiles, dosages, roles=roles, excluded=excluded_masters
)
```

Keep the selection with the roster digest, source assay and publication
records, original role choices and family exclusions. Report both
digests, exclusion counts and the retained denominator for each pool.
Recompute the [per-marker counts](genetic_kinship/RECONSTRUCTION.md)
after a change in identity decisions. Aggregate frequencies alone cannot
identify which people supplied them.
