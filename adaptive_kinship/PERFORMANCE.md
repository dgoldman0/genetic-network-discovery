# Adaptive Kinship performance

The [global fit and review comparison](#global-background-and-named-reviews)
covers population fitting, reuse and first-degree review on the complete
public reference panel. The earlier GPU tests below measured a different
part of that workload.

Adaptive Kinship 0.3.0 loaded 13,706 public profiles and computed their
genome-wide statistics in **191 seconds** on a Radeon 8060S. The previous
CPU implementation took **524 seconds** on the same machine. A separate
1,024-profile laptop comparison covered the complete stability command,
including segment review. With CUDA it took **121 seconds** instead of
**159 seconds**. Allowing a larger regional batch reduced the CUDA
time to **95 seconds**.

These are single runs on the [41-panel public partition](../tools/experimental/prescreen_benchmark/README.md#reproduce-the-comparison)
and its [fixed laptop subset](../tools/experimental/prescreen_benchmark/batching.md#reproduction).
The baseline was Adaptive Kinship 0.2.0 at toolkit revision
`0cdf4d7cc6be424ac0b8286f8ddefc6858b2af15`. The comparisons test numerical
equivalence and cost. They do not independently establish relationships.

## Genome-wide statistics on 13,706 profiles

The panel retained 789,456 autosomal markers including 167,349 transversions.
The public panel contains no heterozygous calls. Synthetic diploid tests
therefore check half-mismatch contributions separately.
For each of three chromosome groups and both marker sets, the program
computes three square matrices of shared calls, mismatches and expected
mismatches. All seven decoded panel arrays, the cache key and the
[18 matrix digests](benchmark.tsv) matched the CPU baseline.

| Stage | 0.2.0 CPU | 0.3.0 ROCm |
|---|---:|---:|
| Load, decode and filter | 108.42 s | 15.95 s |
| Initialize GPU and compile | — | 0.35 s |
| Compute statistics | 415.73 s | 174.63 s |
| Combined from unrounded times | 524.15 s | 190.92 s |
| Peak host resident memory | 40.11 GiB | 26.84 GiB |

The CPU loads packed genotypes four at a time and filters them without
making a transposed copy of the retained matrix. The GPU counts overlaps
and mismatches. The CPU still computes weighted expectations in the original
marker blocks, so the statistics stage includes substantial CPU work.
The 2.75× combined speedup includes both changes. The full-panel test ended
before fitting the model, correcting regional scores or reviewing segments.

The system had a Ryzen AI Max+ 395, 128 GB RAM, ROCm 10.2, Python 3.13.18
and NumPy 2.5.5. Both runs used 16 CPU threads, CPU baseline first. The GPU
workspace limit was 512 MiB. Times exclude hashing the results. Peak memory
comes from `/usr/bin/time -v` for the whole process, including hashing.

## Stability on 1,024 profiles

Of 523,776 possible pairs, 504,219 passed quality checks. The panel
retained 786,862 markers including 167,341 transversions in 365 windows.
The regional screen sent 66 pairs to segment review. Both marker sets
supported an interval for 36 pairs and 35 had stable segment support.
All six result tables and the freshly built statistics cache matched
the original byte for byte. [Checksums](benchmark.tsv) exclude
`implementation.tsv`, which identifies the source code used by each run.

| Implementation | Regional batch size | Elapsed | Peak host resident memory |
|---|---:|---:|---:|
| 0.2.0 CPU | All pairs | 159.17 s | 3.56 GiB |
| 0.3.0 CPU | 65,536 | 158.86 s | 2.21 GiB |
| 0.3.0 CUDA | 65,536 | 120.63 s | 2.21 GiB |
| 0.3.0 CPU | 524,288 | 128.92 s | 2.80 GiB |
| 0.3.0 CUDA | 524,288 | 95.34 s | 2.96 GiB |

The default batch size saves memory by scoring first and rebuilding the
window factors only for selected pairs. One factor per marker set, pair
and window takes `8 × pairs × windows` bytes. Here the retained array fell
from 1.37 GiB to 188 KiB. Recomputing the weighted window products preserves
the original rounding. That extra pass costs time, and the two CPU timings
at the original and default settings were effectively equal. If all
scorable pairs fit in a batch, the program keeps the full array while
scoring and skips the second pass. On this panel that saved another
25.29 seconds on CUDA at a cost of 0.75 GiB more host memory. With the
larger batch, the CPU changes saved 30.25 seconds over 0.2.0 and CUDA
saved a further 33.58 seconds.

The laptop had an Intel Core i9-11980HK, 32 GB RAM and an 8 GiB GeForce
RTX 3080 Laptop GPU. It used NVIDIA driver 595.99.02, NVRTC 13.0.88,
Python 3.13.7, NumPy 2.3.3 and SciPy 1.16.2. The CUDA runs deliberately
limited the counter to 16 MiB to exercise device batching. These are
whole-command times with four CPU threads and four segment workers.
Adaptive Kinship releases the GPU buffers before starting its Linux
worker pool. Python 3.13 warned about forking a multithreaded process in
the hardware test suites on both systems. The workers completed in all
these tests and timings.

## Global background and named reviews

The full-panel comparison below uses the same 41 public panels and
13,706 profiles as the counting test. Adaptive Kinship 0.4.0 learned
each chromosome rotation from the entire panel. Naming a pair restricts
the later regional review. It leaves the allele frequencies, family
masking rules, minimum support and tree validation criteria unchanged.

### Compare the population fit with 0.3.0

The controlled comparison used 4,096 evenly spaced rows and columns
of the full panel's saved statistics. Both versions received the same
matrices, including the original frequency weights. This isolates the
fit and does not reproduce the statistics of an independently assembled
smaller panel. The 0.3.0 baseline was toolkit revision
`ee5afe409012f1d03ef5590c0b769a74fcf91767`.

The direct comparison and the full review used the same Ryzen system as
the counting test, with 16 CPU threads, NumPy 2.5.5 and SciPy 1.18.1.
Both timed fits ran under Python's `cProfile`. The original version
spent most of its time gathering columns to project everyone onto each
candidate split. Row-wise loops now visit the same peers in the same
order. The cost of the original strided reads depends on matrix width,
so the speed ratio at this size does not predict the full-panel ratio.

The fit reuses residual buffers and releases a node's matrices before
processing its children. GCC compiles the large row loops with OpenMP
and floating-point contraction disabled. `OMP_NUM_THREADS` sets their
thread count, capped at 16 and defaulting to one. NumPy still performs
the row reductions. The separate BLAS thread settings control matrix
products and the eigensolvers.

For supported groups larger than 1,024 profiles, Lanczos iteration
estimates the two largest algebraic eigenvalues from the lower triangle.
Only the leading vector determines the split. The second eigenvalue
helps detect a poorly separated leading direction. A fixed starting
vector makes the iteration repeatable. A close tie, excessive residual
or convergence failure sends the matrix to the original direct solver.
The iterative and direct solvers can differ in floating-point arithmetic.
The checks below cover the tested inputs. Borderline splits and screening
thresholds on new panels can be sensitive to numerical differences.

The 4,096-profile fit took **29.11 s** with 0.4.0 and **211.12 s** with
0.3.0, a **7.25×** speedup in this comparison. All [screening decisions,
hold codes and flat-model triggers](benchmark.tsv) matched before the
roster quality flags were applied. The memberships at export precision,
tree decisions and validation reports matched as well. The maximum
absolute prediction difference was below `2.23 × 10⁻¹⁵`. The largest
score difference was below `4.27 × 10⁻¹³`. All pair scores, mismatch
ratios and adjustments agreed when rounded to six decimal places.

The laptop check used the fixed 1,024-profile subset, the 0.3.0 CPU
moments file, CUDA window counts, four workers and the larger regional
batch. All six stability tables matched the archived 0.3.0 CPU files
byte for byte. This size exercises the direct eigensolver.

### Full-panel first-degree review

The workload comprised 476 unique nominations among 641 people from
the public historical pedigree audit (Study 66, phase 2a). The command
used only the two genetic IDs per nomination. The regional assignments
and relationship labels stayed with the study. Both runs used the same
roster, packed archive, map and saved genome-wide statistics. The
18 matrix digests matched the 0.3.0 baseline. The runs used ROCm for window
counts with a 512 MiB workspace, the default regional batch size and no
external runs of homozygosity. Each run retained the full global panel.

| Stage | Fit created | Saved fit replayed |
|---|---:|---:|
| Global fit or reuse, including pair scores | 325.74 s | 13.18 s |
| Regional correction | 44.29 s | 43.92 s |
| Whole command | 532.96 s | 221.55 s |
| Peak resident memory | 57.16 GiB | 46.56 GiB |

Preparing the moments file separately with 0.3.0 took 195.37 s including
panel loading, counting and writing the file. Adding that duration to
a review includes a second load of the panel. The global step above
includes checking the statistics and writing or reading the fit,
then calculating pair scores. The fit cache occupied 11.57 GiB
in addition to 12.60 GiB for moments. Peak memory is the host process
maximum from `/usr/bin/time -v`.

Of 476 nominations, 462 passed the quality checks in both marker sets
and 14 received an unstable-prediction hold. Ranking the 634 eligible
endpoints against the whole panel reduced regional time from 60.40 s to
44.29 s in separate runs. The [six table checksums](benchmark.tsv) matched
the run with all rows ranked. The cached replay reproduced all six
tables byte for byte.

The 0.3.0 full-panel benchmark ended before model fitting. This test
does not establish a full-panel speed ratio against 0.3.0 or the accuracy
of any nominated relationship.

### Reproduce the fit comparison

Save one full statistics file with the command below, then run the
comparison in both checkouts with the same NumPy, SciPy, BLAS and thread
settings. Set `MOMENTS` to a path accessible from both checkouts. Set
`BUNDLE` to the public partition described above.

```bash
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 MKL_NUM_THREADS=16
python3 -B - "$BUNDLE" "$MOMENTS" <<'PY'
from pathlib import Path
import sys
from adaptive_kinship import gpu, panels

root, cache = map(Path, sys.argv[1:])
p = panels.load_panel(root/"panel.tsv", root/"panel.npz", root/"markers.snp")
with gpu.counter("rocm", 512) as device:
    panels.moments(p, cache, counter=device)
PY
```

```bash
python3 -B - "$MOMENTS" <<'PY'
import cProfile, hashlib, sys, time
import numpy as np
from adaptive_kinship import adaptive

with np.load(sys.argv[1], allow_pickle=False) as z:
    ix = np.linspace(0, 13705, 4096, dtype=int)
    s = np.ascontiguousarray(z["moments"][..., ix[:, None], ix])
profile = cProfile.Profile()
profile.enable()
t = time.perf_counter()
r = adaptive.cross_fit(s)
print("fit seconds", time.perf_counter()-t)
profile.disable()
for name, values in (("reason", r.reason), ("screen", adaptive.screen_mask(r)),
                     ("flat_trigger", r.flat_trigger)):
    print(name, hashlib.sha256(np.ascontiguousarray(values)).hexdigest())
PY
```

### Reproduce the named review

Keep the thread settings, bundle and moments file from the comparison
above. In the 0.4.0 checkout, set `FIT` to a fresh cache path and `OUT`
to a fresh directory. Set `NOMINATIONS` to a UTF-8 tab-separated file
with two genetic IDs per line, no header and no duplicate unordered pairs.
The nomination digest in [benchmark.tsv](benchmark.tsv) uses the
lexically sorted IDs within each pair, rows sorted by both IDs, and
a final newline. The input list stays with the study. Other nominations
exercise the same code with different review costs.

```bash
pairs=()
while IFS=$'\t' read -r a b; do pairs+=(--pair "$a" "$b"); done < "$NOMINATIONS"
review_global_panel() {
    /usr/bin/time -v nice -n 10 python3 -B -m adaptive_kinship first-degree \
        --roster "$BUNDLE/panel.tsv" --archive "$BUNDLE/panel.npz" --snp "$BUNDLE/markers.snp" \
        --moments "$MOMENTS" --fit-cache "$FIT" --out "$OUT" \
        --count-backend rocm --gpu-memory-mib 512 "${pairs[@]}" "$@"
}
review_global_panel
review_global_panel --replay
```

## Scaling and reproduction

For `N` people and `M` retained markers, decoding takes linear time in the
input size. Counting and weighting all pairs still take `O(N² M)` work.
The counter tiles both profile dimensions to fit the GPU workspace.
The host holds the decoded panel, `72 N²` bytes of genome-wide statistics
(12.60 GiB at 13,706 people), model arrays and temporary products. The
regional fit also stores up to 16 peer entries and 24 score terms per
scorable pair. The GPU budget and regional batch size bound separate
parts of the calculation. Neither limits total host memory.

For a tree node with `K` supported people, each iteration of the leading
eigenvector calculation uses a dense `O(K²)` matrix-vector product. The
direct solver can still take `O(K³)` time. The fit also makes repeated
quadratic passes over pair values and projects profiles through the
tree. The number of masking passes and the tree depth have fixed limits.
Peak storage for the global fit remains `O(N²)`. The optional fit cache
stores `66 N²` bytes of prediction, variance, hold and comparison arrays
plus diagnostics. It avoids tree learning on a repeat run. Loading,
checking the counts and scoring the matrices still take time.

For a named review with `Q` distinct eligible endpoints, ranking now
uses `Q × N` similarity entries per fold and takes `O(Q N log N)` sorting
work. Each endpoint still considers all `N` profiles. Regional counting
uses the union of endpoints and selected donors. The full stability and
background screens continue to rank every eligible profile.

Verify the public input digests at the link above. Set `BUNDLE` to the full
partition and run the following once per checkout. The two versions use
the same CPU weighting code. Compare the raw contiguous float32 matrices
on the same host with the same numerical libraries and thread settings.

```bash
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 MKL_NUM_THREADS=16
/usr/bin/time -v nice -n 10 python3 -B - "$BUNDLE" <<'PY'
import hashlib, sys, time
from contextlib import nullcontext
from pathlib import Path
from adaptive_kinship import __version__, panels

root = Path(sys.argv[1])
start = time.monotonic()
p = panels.load_panel(root/"panel.tsv", root/"panel.npz", root/"markers.snp")
print("load", time.monotonic() - start, p.fingerprint())
ctx = nullcontext()
if __version__ != "0.2.0":
    from adaptive_kinship import gpu
    ctx = gpu.counter("rocm", 512)
start = time.monotonic()
with ctx as device:
    ready = time.monotonic()
    sums = panels.moments(p) if device is None else panels.moments(p, counter=device)
    print("setup", ready - start, "statistics", time.monotonic() - ready)
    for fold in range(3):
        for mode, name in enumerate(("all", "tv")):
            for key, mat in zip(("overlap", "mismatch", "expectation"), sums[fold, mode]):
                print(f"fold{fold}_{name}_{key}", hashlib.sha256(mat).hexdigest())
PY
```

For the laptop comparison set `SUBSET` to the fixed subset. Use a fresh
output directory and cache file per command. For 0.2.0 run the CPU command
alone with a different output name. For 0.3.0 run the full set.

```bash
export NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
stability_run() {
    local name=$1
    shift
    /usr/bin/time -v nice -n 10 python3 -B -m adaptive_kinship stability \
        --roster "$SUBSET/panel.tsv" --archive "$SUBSET/panel.npz" --snp "$SUBSET/markers.snp" \
        --workers 4 --moments "work/$name.npz" --out "work/$name" "$@"
}
stability_run cpu
stability_run cuda --count-backend cuda --gpu-memory-mib 16
stability_run cpu-wide --pair-batch-size 524288
stability_run cuda-wide --count-backend cuda --gpu-memory-mib 16 --pair-batch-size 524288
```

Compare `inputs.tsv`, `method.tsv`, `pairs.tsv`, `draws.tsv`, `tracks.tsv`,
`summary.tsv` and the cache files with `cmp`. Within the same implementation,
`--replay` checks result tables across backends. The [hardware tests](../CONTRIBUTING.md#verification-before-opening-a-pr)
also cover diploid heterozygotes, missing calls, partial tiles and replay
of all four commands on synthetic panels.
