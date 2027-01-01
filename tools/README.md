# Source tools for preparing panels and screening relationships

Run these commands from a full source checkout with Python 3.10 or later.
The supported commands cover metadata conversion, packing, merging,
cohort selection, global screening, pair validation, consensus scans,
profile scans and network formatting. They ship with the source archive.
Each of the three wheels installs only its own package.

The documented commands and file contracts are supported. A screen
nominates comparisons for review. Each study still needs independent
controls for its population, assays and thresholds. The optional
[backward snowballing protocol](experimental/BACKWARD_SNOWBALL.md)
remains experimental. See [scope](../SCOPE.md) for the division of work.

Use the standard library for metadata conversion, network formatting
and graph-only selection without an embedding. Other default modes need
NumPy. The HDF5 reader also needs h5py. The examples below use the module
names. For example, run `python3 -B -m tools.select_cohort --help`.
The [original paths](experimental/README.md) remain available for existing scripts.

## Packed inputs

A bundle contains `panel.tsv`, `markers.snp` and `panel.npz`. Before
filtering, the readers require unique Unicode genetic IDs in roster order
and one row of unsigned bytes per ID. Each byte holds four two-bit calls.
The final byte may have unused slots. The scalar `snp_sha256` must match the
exact marker file. Repack an unbound archive from its verified source.

Use [`profile_scan.py`](PROFILE_SCAN.md) to scan one or several aligned
profiles against a reusable historical reference, follow measured links
and validate selected pairs together. The input guide covers diploid
partners, phased copies, release changes and population fit reuse.

## `poseidon_to_roster.py` — Poseidon package metadata & pre-flight adapter

Reads a Poseidon package (`POSEIDON.yml` + `.janno` + optional `.ssf` and
`.bib`, supporting Poseidon v2.x and v3.x) or a standalone `.janno` file,
validates Poseidon's declared `*ChkSum` MD5 digests, and writes:

- `roster.tsv` — curated roster ready for `pack_panel.py --roster` (with UDG
  `tv_only_guard`, sex-aware contamination flags, date bounds, and QC flags)
- `excluded.tsv` — rows filtered below `--min-snps`
- `relations.tsv` — deduplicated pairwise controls parsed from `Relation_To` /
  `Relation_Degree` / `Relation_Type`
- `sequencing_runs.tsv` — parsed `.ssf` ENA/SRA run metadata (when present)
- `poseidon_manifest.tsv` — package provenance, `.bib` DOIs, MD5/SHA-256 hashes,
  and metadata-sparsity audit counts (highlighting fields needing paper
  supplements)
- `identity_audit.tsv` — pre-flight overlap check against an optional
  `--catalog` release directory (`merged.jsonl`, `identities.tsv`, regional
  rosters)
- `lineage_lint.tsv` — pre-flight Y/mt notation check against an optional
  `--trees` (`trees.tsv`) reference tree

### Example

```sh
python3 -B -m tools.poseidon_to_roster \
  --package /path/to/2026_Cohort \
  --min-snps 20000 \
  --catalog /path/to/genetic-networks/current \
  --trees /path/to/genetic-networks/current/context/merged/trees.tsv \
  --out work/cohort_meta
```

## `pack_panel.py` — PLINK 1.9 / EIGENSTRAT to `Adaptive Kinship` bundle

Converts standard PLINK 1.9 SNP-major (`.bed`/`.bim`/`.fam`) or EIGENSTRAT
(`.geno`/`.snp`/`.ind`, auto-detecting text `.geno`, binary `PACKEDANCESTRYMAP`
`GENO`, and transposed binary `TGENO`) into `Adaptive Kinship`'s three-file
input bundle:

- `panel.tsv` — roster (`genetic_id`, `master_id`, `role`, plus optional columns)
- `markers.snp` — chromosome-sorted EIGENSTRAT genetic map in Morgans
- `panel.npz` — 2-bit MSB-first `packed_mat`, Unicode `genetic_id`, and `snp_sha256`
- `pack_manifest.tsv` — SHA-256 checksums plus marker alignment and genotype counts

### Examples

```sh
# 1. Pack a standalone pseudo-haploid PLINK 1.9 panel:
python3 -B -m tools.pack_panel \
  --plink /path/to/cohort \
  --out work/packed_cohort

# 2. Harmonize a Poseidon PLINK or EIGENSTRAT panel onto a shared target .snp map
#    with the roster emitted by poseidon_to_roster.py:
python3 -B -m tools.pack_panel \
  --plink /path/to/2026_Cohort/2026_Cohort \
  --target-snp /path/to/target_1240k.snp \
  --roster work/cohort_meta/roster.tsv \
  --out work/packed_cohort

# 3. Pack an EIGENSTRAT panel (text .geno, PACKEDANCESTRYMAP GENO, or TGENO):
python3 -B -m tools.pack_panel \
  --eigenstrat /path/to/cohort \
  --het-policy pseudo-haploid --seed 2026 \
  --out work/packed_eigenstrat
```

## `merge_panels.py` — Combine packed bundles on a shared `snp_sha256` grid

Stacks two or more packed `Adaptive Kinship` bundles (for example, one or more
Poseidon cohorts plus an existing `AADR` anchor bundle) that share a
byte-identical `markers.snp` grid into a single `panel.tsv` / `markers.snp` /
`panel.npz` / `merge_manifest.tsv` bundle:

```sh
python3 -B -m tools.merge_panels \
  --bundle work/packed_cohort \
  --bundle work/packed_aadr_anchors \
  --labels cohort,aadr_anchors \
  --out work/merged_screen_bundle
```

## `select_cohort.py` — Declarative cohort selector (`cohort_schema: 1`) for bundles & graphs

Extracts reproducible, provenance-pinned cohorts from a packed `Adaptive Kinship`
bundle (`bundle`), a `schema: 1` `Genetic Network Discovery` panel or merged
registry (`graph`), or both synchronized in one cohort directory (`both`) from a
single JSON specification (`cohort_schema: 1`). Supports ordered roles (`focal`,
`anchor`, `background`), global `exclude` (including `cohorts` and `specs` to
subtract saved cohorts or specs), `--complement` / `complement: true` (complement
of a spec within the non-excluded universe), metadata and graph-topology filters
(`panels_*`, `columns_*`, `ranges`, `date_overlap`, `roots_only`, `linked_only`,
`singletons_only`, `family_singletons_only`, recursive `not`), deterministic
per-group caps (`cap`, e.g. site caps or 1-per-family quotients via
`family_component_id`), ancestry-space neighborhoods (`neighbors` over a
`prescreen_global.py` `embedding.npz` with `mean`, `per_seed`, `centroid`, or
`min` distance modes and optional `min_ratio` / `mutual_min_ratio` / hold
exclusions), graph-space neighborhoods (`graph_neighbors` for full
connected-component closure or bounded `k`-hop expansion over `links` or
`family` edges), and dynamic metadata-partition matching (`same_as` /
`different_from` on scalar columns, multi-column tuples, or multi-token columns
like `site`, `country`, `map_id`, `panels`, or `family_component_id`). When a
graph (`--panel` or `--registry`) is supplied—including optionally in `bundle`
mode for topology-only filtering—`link_degree`, `link_component_id`,
`link_component_size`, `family_degree`, `family_component_id`,
`family_component_size`, `map_id`, and `map_ids` are populated automatically.

Use `--date-source birth --dates FILE` with a graph to apply reviewed
[calendar rows](../PEDIGREES.md#which-years-can-fit-together) to `date_overlap`.
Choose `burial` for explicit burial ranges. Birth-only amendments, held dates
and missing bounds cannot satisfy a burial overlap. A held date concerns
chronology. Identity exclusions still require the study's identity policy.
Both modes check the source digest and leave the original fields intact.
The manifest records the choice and input hashes. Graph subsets with retained
amendments include `date_overrides.tsv` bound to the new panel. Pass it
explicitly on reuse. Without a file these two modes read the panel and
available pedigree records. The default `legacy` uses the original inclusive
range columns, then the recorded mean, and takes no override file. Filters
on named metadata columns always use their recorded values.

In `graph` mode, extracted cohorts work on both standalone multi-panel
registries (`source_networks` + standalone `lineages.jsonl`) and legacy
union-mapping releases (`person.networks` + `--source` mappings): per-link
`network` cross-map tags stay intact while `person.networks` (when present)
moves into `source_networks`, `pedigrees.jsonl` is rebound, deduplicated
standalone `lineages.jsonl` is filtered or materialized, and
`projection.jsonl` (including unused `origins`) is pruned so all read-only
`genetic_network` commands run directly on the cohort with zero edits to core
packages. `graph` mode without `--embedding` uses Python 3.10+ stdlib only.

```sh
# 1. Extract a genotype bundle cohort (e.g. pair-centered or site-capped):
python3 -B -m tools.select_cohort bundle \
  --bundle work/merged_screen_bundle \
  --embedding work/global_prescreen/embedding.npz \
  --spec cohort.json \
  --out work/pair_cohort

# 2. Extract a standalone graph cohort (with pedigrees, lineages & projection)
#    from a genetic-networks release:
python3 -B -m tools.select_cohort graph \
  --registry /path/to/genetic-networks/current \
  --spec cohort.json \
  --out work/steppe_graph_cohort

# 3. Extract synchronized genotype bundle + graph into one cohort directory:
python3 -B -m tools.select_cohort both \
  --bundle work/merged_screen_bundle \
  --registry /path/to/genetic-networks/current \
  --spec cohort.json --sync intersection \
  --out work/unified_cohort

# 4. Extract the complement of a cohort spec (respecting its exclude block):
python3 -B -m tools.select_cohort graph \
  --registry /path/to/genetic-networks/current \
  --spec cohort.json --complement \
  --out work/not_cohort
```

## `prescreen_global.py` — Global OOF-SVD pre-screener & uniform-mask duplicate guard

The prescreener reads a prepared packed bundle (`panel.tsv`, `markers.snp`,
`panel.npz`). First it checks all 22 autosomes for duplicate profiles
(`identity_audit.tsv`, `identity_centers.tsv`). A second pass counts overlaps
and mismatches for all markers and separately for transversions. It groups
chromosomes into three folds (`chrom % 3`) and uses two folds to predict
expected mismatches in the third. The rank-`k` model and median absolute
deviation calibration produce `prescreen_leads.tsv`, `calibration.tsv` and
a reusable `embedding.npz` for `stage2_validate.py`.

Use `--basis-col COL=VAL` or `--basis-ids` (a plain ID list or TSV such as
`cohort_members.tsv`) to fit each fold on a reference subset. The prescreener
projects the remaining profiles onto those axes by damped Nyström extension.
Keeping close relatives outside the reference subset reduces the influence
of large families on the ancestry model.

```sh
# 1. All-vs-all multi-continental pre-screen:
python3 -B -m tools.prescreen_global \
  --bundle work/merged_screen_bundle \
  --rank 25 --group-col source_bundle --cross-group-only --save-ratio-matrix \
  --out work/global_prescreen

# 2. Mixed-density query screen (e.g. 1240K query bundle vs denser background),
#    automatically centering both the duplicate guard and SVD on uniform overlap:
python3 -B -m tools.prescreen_global \
  --bundle work/merged_screen_bundle \
  --query-bundle cohort --rank 25 \
  --out work/query_prescreen

# 3. Kin-free reference-basis projection (fit SVD on isolated profiles,
#    project connected profiles out-of-sample, and score bipartite leads;
#    use --basis-ids cohort_members.tsv to supply an external basis such as
#    isolated + 1-per-family):
python3 -B -m tools.prescreen_global \
  --bundle work/partitioned_bundle \
  --basis-col cohort_role=isolated \
  --group-col cohort_role --cross-group-only --rank 25 \
  --out work/bipartite_prescreen
```

### Decoding and optional GPU counting

The loader expands each packed byte to four genotype calls with one table
lookup. It copies consecutive runs of retained markers, switching to indexed
selection for fragmented maps. A heterozygote remains distinct until the
loader has removed excluded markers and padding. Seeded pseudo-haploid
sampling therefore consumes draws in the original profile and marker order.
The same loader serves all backends and `stage2_validate.py`.

NumPy remains the default. Add one of these options to a prescreen command
on Linux to run the overlap and mismatch counts on the first visible GPU.

| Option | Required shared libraries |
|---|---|
| `--count-backend cuda` | NVIDIA driver (`libcuda.so.1`) and CUDA runtime compiler (`libnvrtc.so` and its builtins). The loader checks `$CUDA_PATH/lib64`, `$CUDA_HOME/lib64`, the system loader, `/usr/local/cuda/lib64` and NVIDIA's NVRTC wheels. |
| `--count-backend rocm` | AMD HIP runtime and compiler (`libamdhip64.so` and `libhiprtc.so`) in `$ROCM_PATH/lib` (default `/opt/rocm/lib`) or the system loader. |

Keep `prescreen_gpu.py` and the chosen adapter (`prescreen_cuda.py` or
`prescreen_rocm.py`) beside the script. GPU mode uses the shared runtime
in the checkout's `adaptive_kinship/` directory. For a separate copy of
the scripts, install Adaptive Kinship 0.3.0 or copy its four `gpu*` sources
into an adjacent `adaptive_kinship/` directory. The runtime uses Python's
`ctypes` and compiles the pseudo-haploid variant of the kernel once per
screen. An explicit GPU request stops on a runtime or compiler error.

The kernel packs 32 markers per word. For each pair it counts positions
called in both profiles and positions where the alleles differ within that
intersection. The CPU still selects the marker grid, applies duplicate
holds, fits the ancestry model, calibrates scores and ranks leads. Query
options reduce the duplicate check to query rows against the panel. A full
screen still fits and scores the entire panel before filtering the leads.

Both backends cap the GPU workspace at **2,048 MiB or half the free device
memory at startup, whichever is smaller**. Set `--gpu-memory-mib 512`, for
example, to request a 512 MiB cap. The half-free limit still applies. The
workspace includes staging, packed inputs and two output matrices. Driver,
context and compiler allocations are separate. The prescreen manifest
records the effective budget and peak workspace in bytes.

Each batch covers up to 16,384 markers and a block of profile pairs sized
to fit the budget. Smaller blocks can require more transfers. Self-comparisons
use symmetry to fill the other half of the matrix. A chromosome count can
span at most 16,777,216 markers, keeping totals exact in float32.
The CPU still needs `8 × Q × N` bytes for the two returned matrices for
`Q` queries against `N` profiles, plus the decoded panel and analysis arrays.
For full screening, `Q = N`. The [41-panel benchmark](experimental/prescreen_benchmark/batching.md)
includes a lower-memory check that replays counts one chromosome at a time.

Use `--audit-counts` on both runs to compare counts before scoring. Each
`count_audit.tsv` row identifies the call order, dimensions and SHA-256 of
the row-major float32 overlap matrix followed by the mismatch matrix. The
last two columns time counting (including device transfers) and hashing
separately. Auditing adds a full read of every result matrix.
Run the optional device tests from the repository root with the matching flag.

```sh
PRESCREEN_TEST_CUDA=1 OPENBLAS_NUM_THREADS=1 python3 -B -m unittest discover \
  -s tools/experimental -p test_prescreen_global.py -v
PRESCREEN_TEST_ROCM=1 OPENBLAS_NUM_THREADS=1 python3 -B -m unittest discover \
  -s tools/experimental -p test_prescreen_global.py -v
```

## `stage2_validate.py` — Parameterized Stage-2 nearest-peer validation runner

The default `--peer-ratios adjusted` uses ancestry-adjusted mismatch
ratios to exclude potential relatives from the comparison group.
Prescreening saves the full `r_all` matrix automatically for up to
2,000 profiles. For larger panels, pass `--save-ratio-matrix` to
`tools.prescreen_global` before reusing the fit. Storing the matrix
costs four bytes per ordered pair before compression.

With a compact embedding, either compute the fit again without
`--embedding` or explicitly choose `--peer-ratios raw`. Raw mode divides
observed mismatch rates by a sampled panel median. This can change the
selected peers and segment results. Check `peer_ratios` in
`stage2_manifest.tsv` and the actual comparison group in `peers.tsv`.

Use `--workers` to score several pairs against a single decoded bundle and
population fit. For an on-demand fit, `--count-backend` and
`--gpu-memory-mib` select the same counters as the global prescreen.
`--save-fit` writes the embedding and peer ratios to `embedding.npz`.
Supply it later with `--embedding` on the same bundle and fit settings.
For intervals specific to individual pairs, provide `--pair-windows`
with tab-separated columns `a b chrom start_cm end_cm`. Each pair must
also occur in the target list.

Runs the recurring pseudo-haploid deep-audit battery on nominated pairs
(`--pair A B` or `--pairs-tsv`) from a packed bundle and optional
`embedding.npz`: pair-specific nearest-`k` unrelated peer selection (with
generic `--peer-exclude-col`, `--exclude-pairs`, and `--peer-min-ratio`),
ungated 4-way (`fwd/rev × all/tv`) two-state pHMM, 6-class substitution
balance (`substitutions.tsv`), and unrelated peer-null interval calibration
(`tracts.tsv`, default 15 peers = 135 intervals), writing explicit peer
provenance (`peers.tsv`) without emitting kinship verdicts. Optional
`--with-pedigree-model` and `--with-genetic-kinship [--loco]` flags call the
separately installed packages only when explicitly requested:

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m tools.stage2_validate \
  --bundle work/merged_screen_bundle \
  --embedding work/global_prescreen/embedding.npz \
  --pairs-tsv work/global_prescreen/prescreen_leads.tsv --max-pairs 50 \
  --peer-k 30 --peer-exclude-col tv_only_guard=1 --null-peers 15 \
  --with-pedigree-model --with-genetic-kinship --loco \
  --out work/stage2_audit
```

## `scan_consensus.py` — Diploid consensus-template haplotype scanner & audit battery

Builds forced-allele consensus templates from diploid carrier genotypes across
curated shared single-copy loci (`--loci` TSV and/or repeatable `--locus`
specs), scans a target packed bundle (`--bundle`, pseudo-haploid or diploid)
on alternating disjoint physical blocks (`--block-bp`, default `250 kb`), and
runs a four-part diagnostic audit on every passing hit:

1. Disjoint alternating-block two-half replication (`d_z`, `h_z`, `d_ztv`,
   `h_ztv`).
2. Per-carrier diploid opposite-homozygote (OH) ratios inside the locus versus
   same-chromosome flanking background (`--oh-pad-bp`, default `5 Mb`),
   reporting best- and worst-carrier all-SNP and transversion ratios.
3. Non-overlapping genetic-bin continuity (`--bin-cm`, default `2 cM`) and
   continuous two-state IBD1 forward-backward HMM spans across every defining
   carrier (`--flank-cm`, default `15 cM`). By default the per-carrier HMM runs
   only on hits passing the `--max-worst-oh` gate (`0.65`) and `--min-locus-cm`
   floor; pass `--hmm-all-hits` to evaluate the HMM on high-OH hits as well.
4. Whole-collection rank-specificity benchmarking across all non-member
   profiles in `--bundle` (`specificity.tsv`), separating lineage-specific
   tracts from widespread ancient background haplotype blocks.

Requires Python 3.10+ and NumPy only in default mode (reading diploid carriers
from a `--diploid-bundle` packed via `pack_panel.py --het-policy keep` or
directly from `--bundle` when heterozygotes are retained). Passing
`--diploid-h5-dir` lazily imports `h5py` to read per-chromosome `GLIMPSE2` /
`ancIBD` HDF5 files harmonized strictly by `(chrom, bp, REF, ALT)`. Optional
`--date-col` + `--direction {all,backward,nonforward}` and `--control-col` /
`--control-ids` support chronological earlier-to-even-earlier scans alongside
built-in positive controls, emitting `loci_summary.tsv`, `hits.tsv`,
`specificity.tsv`, and `scan_manifest.tsv`.

```sh
# 1. Scan a pseudo-haploid target bundle using diploid carriers packed with --het-policy keep:
python3 -B -m tools.scan_consensus \
  --bundle work/merged_screen_bundle \
  --diploid-bundle work/diploid_carriers_bundle \
  --loci curated/shared_loci.tsv \
  --date-col mean_ce --direction backward \
  --control-col is_focal_ctrl=1 \
  --meta-cols panel,mean_ce,site \
  --out work/consensus_scan

# 2. Scan directly from GLIMPSE2/ancIBD per-chromosome HDF5 files (requires h5py):
python3 -B -m tools.scan_consensus \
  --bundle work/merged_screen_bundle \
  --diploid-h5-dir work/ancibd_h5 \
  --min-gp 0.99 --id-alias curated/h5_aliases.tsv \
  --locus L1:chr14:38.82-46.38cm:CARRIER_A,CARRIER_B,CARRIER_C \
  --out work/consensus_scan_h5
```

### When consensus-template scanning has better vs. worse odds

Consensus-template scanning occupies a narrow regime between whole-genome
kinship screens (`>= 12 cM`) and short-tract population background (`< 4 cM`).
Because it tests forced single-copy alleles rather than unphased pairwise
mismatch, its yield depends sharply on seed phasing quality, demographic
geometry, and reference calibration:

| Factor | Better odds | Worse odds |
|---|---|---|
| **Diploid seed coverage & breadth** | High-coverage un-imputed diploid nuclear families (parents and children, or multi-sibling trios) whose Mendelian transmissions phase distinct paternal and maternal copies across all 22 autosomes | A handful of isolated imputed windows, low-coverage imputations anchored to mismatched modern reference panels, or sparse pairs with limited forced-site density |
| **Generational span & demography** | Sharp founder migrations, colonizing bottlenecks, or endogamous horizons separated by roughly `5–20` generations (`~150–600` years), where surviving shared tracts sit in the `6–16 cM` band | Wide chronological gaps (`>= 30–40` generations / a millennium or more) bridging into large, outbred source populations, where surviving segments fragment below `4–6 cM` into common regional haplotype blocks |
| **Target horizon sampling** | Densely sampled source or descendant horizons (hundreds of profiles in the relevant era and corridor) evaluated alongside distant negative-control panels in the same bundle | Sparsely sampled eras where a few burials represent an entire region or multi-century window |
| **Reference allele frequencies** | Ancestry-matched regional/temporal allele frequencies (`--af-col` or `--af-ids`) so shared continental ancestry does not inflate two-half `z`-scores | Global multi-continental allele frequencies pooled over divergent populations, which flood discovery with unrelated same-continent profiles and slow down hit auditing |
| **Target relatedness regime** | Localized distant-kin or founder-lineage segments (typically `~4th–15th` degree or multi-lineage bottleneck sharing), where same-chromosome flanking OH remains near unrelated background | First-degree relatives of a defining carrier, who share `IBD1` across entire chromosomes — depressing flanking `out_oh_pct` and pulling `in_oh / out_oh` toward `1.0` even when discovery `z`-scores are strongly elevated |

In practice, prioritize leads that clear three post-scan checks:

- **Euchromatic hotspot filtering:** Exclude pericentromeric or
  low-recombination windows (wide physical Mb per cM) and loci attracting
  continuous hits across many unrelated profiles in `specificity.tsv`.
- **Structural coherence:** Favor targets accumulating hits across multiple
  chromosomes, tracking exclusively one parent's transmitted copies across
  chromosomes, or overlapping across intermediate and source horizons on the
  same parental copy.
- **Targeted diploid confirmation:** Follow up candidate tracts with
  high-coverage BAM calling or `GLIMPSE2` + `ancIBD`; consensus-template hits
  in bottlenecked horizons remain pseudo-haploid leads reflecting shared
  founder lineages rather than confirmed close pedigrees.

## `format_network.py` — Curated `schema: 1` serializer & `ancIBD` screen formatter

Stdlib-only serializer enforcing [SCOPE.md](../SCOPE.md)'s explicit human-review
boundary between screening and publication:

- **`panel`**: converts explicitly study-curated TSVs (`--people`, optional
  `--links`, `--births`, `--arms`, `--holds`) into canonical `schema: 1`
  `panel.jsonl`, optional `evidence.jsonl`, and `network_manifest.tsv`,
  failing closed if any measured link crosses a held pair or reserved person.
- **`ancibd-screens`**: formats reviewed `ancIBD` segment TSVs (supporting
  both native `StartM/EndM` `ch_all.tsv` and Stage-3 `pair`/`start_cm`
  dialects) bound to an existing `panel.jsonl` release digest into
  `genetic-network-loci --screens` JSONL rows (`basis=screen`).

```sh
# Serialize curated TSVs into canonical schema: 1 JSONL:
python3 -B -m tools.format_network panel \
  --name "Curated Cohort" --build GRCh37 --min-cm 4 \
  --people curated/people.tsv --links curated/links.tsv \
  --births curated/births.tsv --holds curated/holds.tsv \
  --out work/curated_panel

# Format reviewed ancIBD tracts for read-only genetic-network-loci --screens:
python3 -B -m tools.format_network ancibd-screens \
  --panel work/curated_panel/panel.jsonl \
  --ancibd results/ch_all.tsv --source ancIBD_v0.8 \
  --match-master-id --min-cm 8 --min-snp-density 220 \
  --out work/ancibd_screens
```

## Before dropping a repeated sample

Keep the package, assay, skeletal identifier and reported relationship through the first comparison. On a harmonized map, compare the proposed repeats across all 22 autosomes both within and between sources. Check overlap, mismatch relative to local peers, sex and lineage calls in both records. Review unexpected matches as well as declared duplicates. A Poseidon `Relation_To` entry alone cannot identify which assay to retain. Keep unresolved identities out of both the evaluation and the reference set.

Two public studies illustrate why the comparison unit matters.

* In [the modern comparison panel](https://github.com/dgoldman0/adna-cross-site-kinship/tree/main/70_non_european_mesoscale), screening 3,282 modern `.DG` records on 120,000 transversions removed 139 technical replicates. Excluding 22 relatives for a population analysis left 3,121 people. Retain the distinction when preparing a family analysis.
* In [the 41-panel sibling review](https://github.com/dgoldman0/adna-cross-site-kinship/tree/main/67_unannotated_pedigrees), pairs had to show substantial sharing of both copies on all markers and again on transversions. Among pairs with comparable mitochondrial calls, 6 of 34 in the Gretzinger series and 16 of 98 in the Wang–Hofmanová series disagreed, against 1 of 255 elsewhere. Another 7, 6 and 71 pairs respectively lacked a comparison. Check both lineage records before using a mismatch to orient a parent. Selection on autosomal evidence and reuse of siblings within families preclude estimating an archive-wide error rate from these fractions.

## Guardrails

- **Poseidon checksum & sex-aware QC (`poseidon_to_roster.py`):** Fails closed
  on `POSEIDON.yml` `*ChkSum` MD5 mismatches unless `--no-verify-checksums` is
  set, ignores diploid female `ANGSD` X-chromosome values rather than emitting
  false contamination warnings, flags `UDG = minus` libraries (`tv_only_guard=1`),
  and flags missing calibrated dates without fabricating calendar bounds from
  uncalibrated radiocarbon BP values.
- **Explicit heterozygote policy (`pack_panel.py --het-policy`):** Defaults to
  `reject` so diploid heterozygotes (dosage `1`) cannot silently enter
  `Adaptive Kinship`'s pseudo-haploid screens (`0`/`2`/`3`). Pass
  `--het-policy missing`, `--het-policy pseudo-haploid --seed <int>`, or
  `--het-policy keep` explicitly when diploid calls are present.
- **Map units (`pack_panel.py --bim-cm-units`):** Auto-detects Morgans (`<= 10`)
  versus centiMorgans (`> 10`, divided by `100`) on `.bim` column 3, and rejects
  all-zero genetic maps unless `--target-snp` supplies genetic positions.
- **Conservative harmonization (`pack_panel.py --target-snp`):** Drops duplicate
  physical positions `(chrom, bp)` and keeps strand flipping **off** by default.
  Passing `--allow-strand-flip` enables non-ambiguous complement flips while
  dropping all `A/T` and `C/G` loci.
- **Fail-closed merging (`merge_panels.py`):** Rejects mismatched `snp_sha256`
  grids, duplicate `genetic_id` rows (unless `--on-duplicate-id keep-first` is
  passed), and duplicate `PRIMARY` `master_id` values across distinct profiles.
- **Strict declarative cohort schema (`select_cohort.py`):** Rejects unknown
  JSON keys, duplicate JSON keys, forward role references in `neighbors.seeds`,
  `graph_neighbors.seeds`, or `same_as`/`different_from` `seeds`, cyclic
  `exclude.specs` references, graph-topology selectors without
  `--panel`/`--registry`, mismatched `embedding.npz` `snp_sha256` digests,
  companion release mismatches, empty selections (or empty complements), and
  partial bundle/graph mismatches under default `--sync strict`. Keeps
  `panel.tsv` `role` intact while recording cohort roles in `cohort_role` and
  `cohort_members.tsv`.
- **Mixed-density duplicate & reference-basis SVD guard (`prescreen_global.py`):**
  Automatically restricts duplicate-guard centering and OOF-SVD to the uniform
  overlap mask when `--query-bundle`, `--query-ids`, or `--uniform-bundle-mask`
  is set, and masks detected duplicate holds before SVD fitting (including
  across projected-to-reference pairs) so identical skeletons do not absorb
  low-rank ancestry axes. When `--basis-col` or `--basis-ids` is supplied, each
  fold's eigenbasis and row-median centering use only the designated reference
  set (`>= 4` profiles), projecting non-basis profiles via Wigner-damped
  Nyström extension (`alpha = sigma_R * sqrt(n_R)`) into aligned `embedding.npz`
  coordinates and calibrating `MAD` on cross-group pairs (when `--group-col` is
  set) or reference-only pairs otherwise. Fails closed if `--basis-col` and
  `--basis-ids` are combined or paired with `--identity-only`.
- **Diploid carrier & polarity guards (`scan_consensus.py`):** Requires `>= 2`
  distinct carriers per locus, verifies `markers.snp` SHA-256 identity between
  `--bundle` and `--diploid-bundle` (or drops duplicate physical positions and
  harmonizes exact `(REF, ALT)` orientation when using `--diploid-h5-dir`),
  fails closed if a defining carrier exhibits `< 2%` heterozygosity (guarding
  against accidentally passing pseudo-haploid genotypes as diploid carriers,
  unless `--allow-no-het-carriers` is explicitly set), and fails closed if any
  carrier present in both the diploid source and `--bundle` shows `< 90%`
  homozygote polarity concordance across `>= 200` shared sites.
- **No automated link promotion (`stage2_validate.py`, `scan_consensus.py`, `format_network.py`):**
  `stage2_validate.py` and `scan_consensus.py` emit purely descriptive
  diagnostics, continuity flags, and specificity/peer provenance, while
  `format_network.py` accepts only explicitly curated TSV inputs (failing
  closed on held-pair links) and keeps `ancIBD` imports tagged as `basis=screen`.

## Reusing a fit from Python

The profile validator calls `tools.prescreen_global.run(PrescreenOptions(...))`
and `tools.stage2_validate.run(ValidationOptions(...))` directly. Both
commands use the same options and defaults as the Python calls. The
validator decodes the bundle once per batch and checks the input and
implementation digests before reusing saved results. Recreate saved fits
when those digests change.

## Verification

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m unittest discover -s tools/experimental -v
```
