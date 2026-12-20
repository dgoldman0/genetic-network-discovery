# From two comparisons to a family hypothesis

The read-only command `python3 -m genetic_network.pedigrees` works on the existing portable historical panel. It uses supported segments and optionally a second file of reviewed leads, family roles and birth ranges. It never adds a link, issues a request, assigns a family from a ranking or changes the shared register. A contributor can send just the panel for an initial search. Pass an existing register with `--state` to include supported returns.

## Example

With the Pacific panel in the working directory, these searches hide the recorded outer comparison. The first lists possible pairs through the man in the middle. The second ranks every potential intermediary. The third compares family configurations for the three people in that order. Each export requires a new directory.

```sh
python3 -m genetic_network.pedigrees pacific.jsonl --via I24517.AG \
  --hide I24576.AG I24596.AG --out work/forward
python3 -m genetic_network.pedigrees pacific.jsonl --between I24576.AG I24596.AG \
  --hide I24576.AG I24596.AG --out work/reverse
python3 -m genetic_network.pedigrees pacific.jsonl --trio I24576.AG I24517.AG I24596.AG \
  --hide I24576.AG I24596.AG --out work/trio
```

Use `--via '*'` to search all intermediaries. Forward search lists pairs without a registered relationship, lead or measured link. Reverse search keeps people even if a comparison has yet to be made. Both rank by number of arms with measured segments, number with any evidence, then longest common interval meeting the genetic and physical overlap rules. Equal scores receive the same rank. A missing arm requests a check. A lead with no measured interval also needs segment review before it could be used in placement. The two references in `candidates.tsv` identify the longest overlap, if any. Position alone cannot identify a shared chromosome copy. A person under reservation and a trio affected by an identity hold are excluded. Repeat `--hide X Y` to mask additional pairs. Identity holds always remain in force.

## The optional file

Pass `--evidence FILE` with one JSON object per line. Every row has `release` equal to the canonical panel digest printed in the summary and a nonempty `source`. A file belongs to one panel. Recheck the identifiers and reissue the evidence for any different release, including a merged collection.

* A `birth` row contains `kind`, `release`, `source`, `person`, and integer `early` and `late` years. An optional `sex` takes M, F or ?. Supply plausible birth years after accounting for age at death. An archaeological mean date alone sets no direction.
* An `arm` row contains `kind`, `release`, `source`, `a`, `b`, `evidence`, `markers`, `detection`, `copy` and `parent`. Use at most one reconciled row per unordered comparison. Evidence takes `hold` for identity concerns, `lead` for a qualified genome-wide screen, `screen_segment` for additional screening support, `recorded` for a documented relationship, or `parent_child` for that specific relationship. Only the last accepts a person's ID as the parent. Otherwise supply `unknown`. Use a count and a probability from zero to one for markers and detection, or JSON null for unavailable measurements. Copy is a source description or `unknown`. These annotations preserve the evidence for review. Neither a probability nor a reported copy adds a segment or changes a score.

## Interpretation

The `--trio A B C` report uses the two arms alone. Dates, recorded parental directions and compatibility of recorded sexes for joint parents are separate columns. The date test solves all birth inequalities together, using 12–60 years per generation. The templates cover directed chains, ancestors on different sides of B, separate branches from B, full siblings, individual links and unrelated founders. One to three steps per arm and a four-plus-four sensitivity comparison allow unobserved generations. Single-arm alternatives span one to four steps. Some complex pedigrees, including multiple recent paths, are outside this set. Feasibility describes the listed templates only. A degree of zero denotes no genealogical connection in a model. Without parental roles, a link gives a place to test and forces no relationship.

The separate joint observation model in the ancient DNA toolkit can use these templates to compare inheritance histories. Its scores and simulated recovery rates belong to the measurement study. A person may be related to both endpoints through different parents. A path with two strong arms can therefore coexist with unrelated endpoints. The output keeps the competing possibilities visible.
