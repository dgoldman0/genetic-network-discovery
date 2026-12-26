#!/usr/bin/env python3
"""Check GPU counts on the public 41-panel benchmark, one chromosome at a time."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from prescreen_cuda import CudaCounter
from prescreen_global import file_sha256, load_autosomal_map
from prescreen_rocm import RocmCounter


INPUTS = {
    "panel.tsv": "073aa05f48d0d53c199e8a9659d5d3d8a0b312c6bcce4be69e1dca3ce784e4a6",
    "markers.snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "panel.npz": "a995d4ef8d57d33a86457bf1e7f89ae8f05ee0da058e7732b870abf8855b848b",
}


def _rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _chromosome(chrom, packed, smap, groups):
    # This particular panel has only primary rows and no heterozygotes.
    # Bound the unpacking temporaries independently of the number of people.
    loci = np.flatnonzero(smap.chrom == chrom)
    idx = smap.idx[loci]
    lo, hi = idx[0] // 4, idx[-1] // 4 + 1
    codes = (np.arange(256)[:, None] >> [6, 4, 2, 0]) & 3
    table = np.array([0, 3, 1, 2], dtype=np.uint8)[codes].view(np.uint32).ravel()
    g = np.empty((len(packed), len(idx)), dtype=np.uint8)
    for i in range(0, len(g), 64):
        calls = np.take(table, packed[i:i + 64, lo:hi], mode="clip").view(np.uint8)
        np.take(calls, idx - 4 * lo, axis=1, out=g[i:i + 64], mode="clip")
    if g.max() == 3:
        raise ValueError(f"Unexpected heterozygote on chromosome {chrom}")

    # Use a site only if at least one profile in every source has a call.
    mask = np.ones(len(idx), dtype=bool)
    for group in groups:
        observed = np.zeros(len(idx), dtype=bool)
        for i in range(0, len(group), 128):
            observed |= (g[group[i:i + 128]] != 2).any(axis=0)
        mask &= observed
    return np.take(g, np.flatnonzero(mask), axis=1, mode="clip"), smap.tv[loci][mask]


def _check(counter, block, g):
    expected = tuple(int(block[key]) for key in ("left", "right", "markers"))
    if expected != (len(g), len(g), g.shape[1]):
        raise ValueError(f"Grid mismatch for block {block['block']}")
    start = monotonic()
    ov, d = counter(g, g)
    counted = monotonic()
    digest = sha256(ov)
    digest.update(d)
    if digest.hexdigest() != block["sha256"]:
        raise ValueError(f"Count mismatch for block {block['block']}")
    if not 0 < counter.workspace_bytes <= counter.budget_bytes:
        raise RuntimeError("GPU workspace outside the configured budget")
    print(block["block"], block["pass"], block["chromosome"], block["markers"],
          f"{counted - start:.6f}", f"{monotonic() - counted:.6f}",
          counter.workspace_bytes, digest.hexdigest(), sep="\t", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bundle", type=Path, required=True, help="Original public partitioned bundle")
    ap.add_argument("--count-backend", required=True, choices=("cuda", "rocm"))
    ap.add_argument("--gpu-memory-mib", type=int, default=512, help="GPU workspace cap in MiB")
    ap.add_argument("--chromosome", type=int, choices=range(1, 23), help="Check just one autosome")
    args = ap.parse_args()
    cls = CudaCounter if args.count_backend == "cuda" else RocmCounter
    counter = cls(args.gpu_memory_mib)
    for name, expected in INPUTS.items():
        if file_sha256(args.bundle / name) != expected:
            raise ValueError(f"{name} differs from the original 41-panel input")

    blocks = _rows(HERE / "counts.tsv")
    roster = _rows(args.bundle / "panel.tsv")
    sources = np.asarray([r["source_bundle"] for r in roster])
    groups = [np.flatnonzero(sources == source) for source in np.unique(sources)]
    smap = load_autosomal_map(args.bundle / "markers.snp")
    with np.load(args.bundle / "panel.npz", allow_pickle=False) as z:
        packed = z["packed_mat"]

    print("block", "pass", "chromosome", "markers", "count_seconds", "hash_seconds",
          "workspace_bytes", "sha256", sep="\t", flush=True)
    with counter:
        for chrom in [args.chromosome] if args.chromosome else range(1, 23):
            g, tv = _chromosome(chrom, packed, smap, groups)
            selected = [b for b in blocks if int(b["chromosome"]) == chrom]
            if [b["pass"] for b in selected] != ["identity", "all", "tv"]:
                raise ValueError(f"Incomplete reference for chromosome {chrom}")
            for block in selected:
                if block["pass"] == "tv":
                    _check(counter, block, np.take(g, np.flatnonzero(tv), axis=1, mode="clip"))
                else:
                    _check(counter, block, g)
            del g


if __name__ == "__main__":
    main()
