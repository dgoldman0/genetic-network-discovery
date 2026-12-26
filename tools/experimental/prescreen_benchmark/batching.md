# Faster decoding and bounded GPU counting

The ordinary Radeon screen of 13,706 profiles took **217.99 seconds**,
down from 312.47 seconds with the previous decoder. Both runs produced
the same [five study files](outputs.tsv), including the 88,243 ranked leads
and the compressed embedding with its full ratio matrix. On an 8 GiB
GeForce RTX 3080 Laptop GPU, CUDA reproduced the NumPy counts for every
chromosome at full panel size. The end-to-end laptop comparison used a
1,024-profile subset because the full analysis needed 60.64 GiB of host
memory.

## Full screen and decoder check

The [original comparison](README.md) identifies the public 41-panel
bundle, fixed reference group, thresholds, software and Radeon 8060S
system. The screen still compares 93,920,365 pairs. The new
loader and both GPU backends preserve the marker mask, random seeds,
ancestry fit, calibration and ranking.

| Radeon run | GPU workspace used | Elapsed time | Peak process memory |
|---|---:|---:|---:|
| Previous ordinary screen at `1172619` | — | 312.47 s | 60.63 GiB |
| New ordinary screen, default 2,048 MiB cap | 1,754.45 MiB | 217.99 s | 60.64 GiB |
| New audited screen, 512 MiB cap | 511.96 MiB | 268.74 s | 60.63 GiB |

The audited screen spent 38.47 seconds counting and 39.64 seconds hashing
the results. Both the workspace cap and the audit setting differed from
the ordinary screen. The audit confirmed all 66 [reference digests](counts.tsv).
Both new screens reproduced all five files byte for byte. Each configuration ran
once with 16 CPU threads. File caching and other system activity can
affect these wall times.

A separate one-thread comparison timed `load_packed_bundle` on the
same input with seed 2042, first at `1172619` and then with the new
decoder. Input hashing, roster checks, marker parsing and decoding
together fell from **104.90 to 7.48 seconds**. Both versions returned
the same profile order and marker indices. The SHA-256 of all
16,858,051,056 row-major genotype bytes was
`e46ca708b7a93a4c1b61abc877d40b196651e8f5daf4ada7c8b7cf78518b52dd`
in each case. This panel contains no heterozygotes. Synthetic controls
cover seeded sampling, conversion to missing calls and rejection after
marker and profile selection.

## Count checks with less system memory

The [replay tool](replay_counts.py) verifies the three input checksums,
keeps the packed panel in memory and expands one chromosome at a time.
For each chromosome it counts all retained sites twice, once for each
screening pass, then counts the transversions. It verifies the dimensions
and combined overlap and mismatch checksum against the NumPy result
for each block. It skips model fitting, duplicate decisions and export.

| Device and cap | Counting | Hashing | Whole replay | Peak process memory |
|---|---:|---:|---:|---:|
| Radeon 8060S, 2,048 MiB | 23.55 s | 39.21 s | 83.43 s | 6.51 GiB |
| RTX 3080 Laptop, 512 MiB | 201.09 s | 57.97 s | 310.38 s | 6.77 GiB |
| RTX 3080 Laptop, 2,048 MiB | 143.13 s | 56.62 s | 243.24 s | 6.61 GiB |

All 66 matrix pairs matched at each setting. The default 2,048 MiB cap
saved 58 seconds of counting on the laptop. [Per-chromosome count times](batched_counts.tsv)
include device transfers and reassembly of the two dense host matrices.
The 512 MiB Radeon column comes from the audited full screen. The separate
replays used a single CPU thread. The 512 MiB CUDA replay used a development
version that grouped sources inside each chromosome. Whole replay times also include loading,
compilation, marker selection and hashing. Different host CPUs, memory
systems and software affect these measurements.

For a 16,384-marker batch, the 512 MiB limit allowed 6,784 profiles per
side of a block. The 2,048 MiB limit accommodated all 13,706 profiles in
one block. Smaller budgets can repeat input transfers, and the CPU copies
off-diagonal results into their transposed positions. Both budgets leave
room for the driver and other applications on the tested laptop. The
workspace limit covers arrays allocated by the counter. The GPU runtime
and the rest of the analysis use additional memory.

## Complete laptop screens

The laptop had an Intel Core i9-11980HK, 32 GB of system memory, NVIDIA
driver 595.99.02, NVRTC 13.0.88, Python 3.13.7, NumPy 2.3.3 and OpenBLAS
0.3.30. The subset retained 768 reference profiles and 465,440 sites
observed across every represented source. Both backends used four CPU
threads and enabled the count audit. CUDA ran under a 16 MiB cap to force
batching even on this smaller panel.

| NumPy large-page requests | NumPy counting | CUDA counting | NumPy screen | CUDA screen |
|---|---:|---:|---:|---:|
| Default | 66.22 s | 1.19 s | 112.57 s | 43.92 s |
| Disabled for the process | 25.77 s | 1.14 s | 40.81 s | 17.53 s |

Every run returned the same 66 count digests and five byte-identical
result files, including 910 ranked leads. Each pair ran once, CPU first.
The first full-size CUDA replay showed costly host memory allocation
and was interrupted during chromosome 2. Setting
`NUMPY_MADVISE_HUGEPAGE=0` for the laptop replays reduced that overhead.
The prescreener leaves this environment setting to the caller. The
timing benefit may depend on the host's memory state.

## Reproduction

Set `BUNDLE` to the [original public partition](README.md#reproduce-the-comparison).
The following commands run from the repository root. For a short check,
append `--chromosome 22`. On AMD hardware select `rocm`. The Radeon runs
used the system's default NumPy page settings.

```bash
for cap in 512 2048; do
    NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
        /usr/bin/time -v nice -n 10 python3 -B tools/experimental/prescreen_benchmark/replay_counts.py \
        --bundle "$BUNDLE" --count-backend cuda --gpu-memory-mib "$cap"
done
```

To reproduce the ordinary full screen, use the [original command](README.md#reproduce-the-comparison)
with `--count-backend rocm` and omit `--audit-counts`. For the bounded
audit, keep `--audit-counts` and add `--gpu-memory-mib 512` to the Radeon
command. For the laptop subset, preserve the original roster order and
marker file.

```bash
python3 -B - "$BUNDLE" work/subset <<'PY'
from pathlib import Path
import sys
import numpy as np

src, dst = map(Path, sys.argv[1:])
dst.mkdir(parents=True)
idx = np.linspace(0, 13705, 1024, dtype=int)
lines = (src / "panel.tsv").read_bytes().splitlines(keepends=True)
(dst / "panel.tsv").write_bytes(lines[0] + b"".join(lines[i+1] for i in idx))
(dst / "markers.snp").symlink_to((src / "markers.snp").resolve())
with np.load(src / "panel.npz", allow_pickle=False) as z:
    np.savez(dst / "panel.npz", genetic_id=z["genetic_id"][idx],
             packed_mat=z["packed_mat"][idx], snp_sha256=z["snp_sha256"])
PY
```

Use `work/subset` as the bundle in the same screen commands. Set all
thread limits to four, retain `--audit-counts` on both runs and use
`--count-backend cuda --gpu-memory-mib 16` for the GPU run. Choose fresh
output directories for each comparison. Repeat the pair with
`NUMPY_MADVISE_HUGEPAGE=0` set for both processes.
