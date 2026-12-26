# Adaptive Kinship counting and regional memory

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

## Scaling and reproduction

For `N` people and `M` retained markers, decoding takes linear time in the
input size. Counting and weighting all pairs still take `O(N² M)` work.
The counter tiles both profile dimensions to fit the GPU workspace.
The host holds the decoded panel, `72 N²` bytes of genome-wide statistics
(12.60 GiB at 13,706 people), model arrays and temporary products. The
regional fit also stores up to 16 peer entries and 24 score terms per
scorable pair. The GPU budget and regional batch size bound separate
parts of the calculation. Neither limits total host memory.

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
