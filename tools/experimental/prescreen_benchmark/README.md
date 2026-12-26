# GPU counting in the 41-panel prescreen

The [decoder and GPU batching follow-up](batching.md) covers CUDA and ROCm,
including an ordinary full-panel run in **217.99 seconds** and a replay for
machines with less system memory. The measurements below document the
original ROCm implementation at `1172619`.

The Radeon 8060S shortened an audited screen of **93,920,365 pairs from
948.34 to 348.95 seconds**. Every one of the 66 [count checksums](counts.tsv)
matched the 16-thread NumPy baseline. The [five result files](outputs.tsv)
were byte-identical across the archived study and all three replays, including
all 116 duplicate flags, the calibration, 88,243 ranked leads, the ancestry
coordinates and the full ratio matrix.

With the optional count audit off, the ordinary GPU command took
**312.47 seconds**. The original study recorded 916.69 seconds on the CPU
without that audit. These separate runs give a practical estimate of about
ten minutes saved per full screen. The paired audited timings below use the
same thread limits and software environment.

## Where the time went

| Work in the audited runs | NumPy | ROCm |
|---|---:|---:|
| Load and decode the bundle | 105.74 s | 104.72 s |
| Count all markers for duplicate checks | 288.17 s | 9.65 s |
| Count all markers for the ancestry model | 289.64 s | 9.57 s |
| Count the 134,437 transversions | 43.79 s | 6.18 s |
| Hash the returned matrices | 39.86 s | 39.49 s |
| Remaining work including marker selection, fitting, scoring and export | 181.14 s | 179.34 s |
| **Total** | **948.34 s** | **348.95 s** |
| CPU time summed across threads | 160.85 min | 6.29 min |
| Peak process resident memory | 60.55 GiB | 60.63 GiB |

The [run timings](runs.tsv) include device setup and transfers. Counting
alone fell from 621.59 to 25.40 seconds (24.5×). Loading and decoding the
panel then took four times as long as all counting combined. Both paths
still hold the decoded panel and dense score matrices in memory. The GPU
reserved up to 1.66 GiB in explicit buffers on the same shared-memory
machine. Process resident memory and device allocations may overlap.

Each complete configuration ran once, sequentially, on a Ryzen AI Max+ 395
with 128 GB of memory, Python 3.13.18, NumPy 2.5.5, OpenBLAS
0.3.34.237.2 and ROCm 10.2. The CPU replay ran first. The comparison uses
elapsed seconds from the prescreen manifest. Timings vary with machine
load and file caching. The CPU replay also overlapped brief synthetic GPU
correctness tests. The 2.72× overall speedup applies to this panel and
configuration.

## What the replay tests

The 41-panel screen in `adna-cross-site-kinship`, Study 64, Wave 5, used a
fixed roster of 13,706 genotyped people, covering 93,920,365 unordered
pairs. The historical roster also matches registry release
`d161a081d1996c69996ca11a00ab9d09109cf79f7b9546dd69ac3633483f0ad3`
after excluding the seven Tàrrega profiles off the joint grid.
The test retains the study's 10,250 reference profiles and projects the
other 3,456. It uses 691,044 of the 1,229,976 eligible autosomal sites,
requiring observations in every source bundle. The replay keeps the
assignments fixed despite subsequent changes to family links.

The CPU run used the original NumPy implementation at Discovery revision
`36c6c4cf4df300aac86b251d31063973a758f315`. A timing wrapper hashed each
pair of count matrices on return. The GPU run used the same audit inside
the experimental helper. The GPU packs markers into bits and counts
observed positions and differences within each pair's overlap. For symmetric
comparisons it computes each off-diagonal block once and copies its transpose.
This measures the combined change in algorithm and hardware. Both runs use
the same NumPy code for all statistical decisions.

## How batch size affected chromosome 22

[Four timed repetitions per backend](scaling.tsv) used the first rows of
the same panel and its 9,823 retained chromosome 22 markers. For square
cases both inputs were views of the same array. For rectangular cases
the first input was a separate copy of the query rows. Each case had one
warm-up per backend. The first timed trial ran the GPU first, and trials
alternated the order. Every count digest agreed. The largest case also
reproduced the chromosome 22 digest from the full screen.

| Rows compared | CPU median | GPU median | Speedup |
|---|---:|---:|---:|
| 256 × 256 | 8.28 ms | 0.80 ms | 10.4× |
| 1,024 × 1,024 | 46.75 ms | 2.82 ms | 16.6× |
| 4,096 × 4,096 | 439.11 ms | 27.17 ms | 16.2× |
| 8,192 × 8,192 | 1,534.55 ms | 111.36 ms | 13.8× |
| 13,706 × 13,706 | 4,077.34 ms | 245.01 ms | 16.6× |
| 1 × 13,706 | 105.89 ms | 9.31 ms | 11.4× |
| 16 × 13,706 | 110.58 ms | 9.75 ms | 11.3× |
| 256 × 13,706 | 193.15 ms | 15.90 ms | 12.1× |

These times include packing the operands, transferring data and returning
both matrices. The calls were already decoded in host memory. Device
initialization and compilation took 190 ms once before the series. For a
single 256 × 256 count, that cost exceeds the entire CPU time. A full
screen initializes the device once and reuses the buffers across chromosomes.

## Reproduce the comparison

The input manifest is
`64_global_coverage_expansion/10_unified_deep_sweep/outputs/prescreen_manifest.tsv`
at `adna-cross-site-kinship` revision
`a9c8624666a8843decd2b66494809b6742c3a074`. The partition uses
`genetic-networks` release
`a165601a485027b7ff3e443fe09cb8cd09b209a40a74c68fa9187f77eada8f4e`.
Use the study's prepared public bundle and verify these SHA-256 digests.

| Input | SHA-256 |
|---|---|
| `panel.tsv` | `073aa05f48d0d53c199e8a9659d5d3d8a0b312c6bcce4be69e1dca3ce784e4a6` |
| `markers.snp` | `8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0` |
| `panel.npz` | `a995d4ef8d57d33a86457bf1e7f89ae8f05ee0da058e7732b870abf8855b848b` |

Set `BUNDLE` to the partitioned cohort directory. These Bash commands run
the current helper twice using its built-in audit. Both output directories
must be new or empty.

```bash
set -eu
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 NUMBA_NUM_THREADS=16 MKL_NUM_THREADS=16
for backend in numpy rocm; do
    /usr/bin/time -v nice -n 10 python3 -B tools/experimental/prescreen_global.py \
        --bundle "$BUNDLE" --out "work/$backend" --count-backend "$backend" \
        --audit-counts --uniform-bundle-mask --basis-col cohort_role=isolated \
        --group-col cohort_role --save-ratio-matrix --rank 25 --seed 42 \
        --max-ratio 0.985 --min-z 4.0 --min-z-tv 2.0 --min-ov-all 20000 --min-ov-tv 4000
done
for f in identity_centers.tsv identity_audit.tsv calibration.tsv prescreen_leads.tsv embedding.npz; do
    cmp "work/numpy/$f" "work/rocm/$f"
done
cmp <(cut -f1-5 work/numpy/count_audit.tsv) <(cut -f1-5 work/rocm/count_audit.tsv)
cmp <(grep -Ev '^(elapsed_seconds|count_backend|gpu_)' work/numpy/prescreen_manifest.tsv) \
    <(grep -Ev '^(elapsed_seconds|count_backend|gpu_)' work/rocm/prescreen_manifest.tsv)
```

Remove `--audit-counts` for an ordinary run. The extra checksums read
99.19 GB of count data in this example. Segment validation, pedigree
inference and registry updates lie outside this timing comparison.
