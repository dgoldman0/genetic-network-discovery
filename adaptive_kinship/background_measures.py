"""Checkpoint the measured comparisons under the package implementation digest."""
from functools import partial
import hashlib
import os
import time

import numpy as np

from .panels import digest, read, write
from .stability import inspect, worker_pool
from . import IMPLEMENTATION

CAP = 50000
SEED = 20261219
NUMERIC = ("index", "total", "longest", "joint", "passes", "votes", "retained")


def plan(p, data, fixed=()):
    """The reference sample is chosen before routing or adding diagnostic comparisons."""
    n = len(data["i"])
    sample = np.ones(n, bool)
    if n > CAP:
        sample[:] = False
        rng = np.random.Generator(np.random.PCG64(SEED))
        sample[rng.choice(n, CAP, replace=False)] = True
    route = (data["z"][0] >= 1.5) & (data["z"][1] >= .5)
    if np.any(data["trigger"] & ~route):
        raise ValueError("Wider search omitted an original trigger")
    manual = np.zeros(n, bool)
    ids = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
    for row in fixed:
        i, j = sorted((ids[row["id1"]], ids[row["id2"]]))
        a, b = np.searchsorted(data["i"], (i, i+1))
        k = a+np.searchsorted(data["j"][a:b], j)
        if k == b or data["j"][k] != j:
            raise ValueError("Missing frozen diagnostic comparison")
        manual[k] = True
    return sample, route, manual


def fingerprint(p, result, data):
    h = hashlib.sha256((p.fingerprint() + IMPLEMENTATION).encode())
    for arr in (result.overlap, result.adjustment, result.predictions, result.reason, data["i"],
                data["j"], data["index"], data.get("factor_pairs"), data["factor"], data["ratio"]):
        if arr is None:  # The dense Python interface uses the original pair order.
            continue
        h.update(str((arr.shape, arr.dtype)).encode())
        h.update(np.ascontiguousarray(arr).view(np.uint8))
    return h.hexdigest()


def load_block(path, keys):
    if digest(path) != path.with_suffix(".sha256").read_text().strip():
        raise ValueError("Changed marker checkpoint")
    rows = read(path)
    for row in rows:
        for k in NUMERIC:
            row[k] = int(row[k])
    if [r["index"] for r in rows] != keys:
        raise ValueError("Unexpected checkpoint pair order")
    return rows


def measure(name, panel, result, data, masks, workers, cache):
    selected = np.flatnonzero(np.logical_or.reduce(masks))
    signature = fingerprint(panel, result, data)
    schedule = hashlib.sha256(selected.astype("<i8").tobytes()).hexdigest()
    folder = cache/name/signature/schedule
    folder.mkdir(parents=True, exist_ok=True)
    records = {}
    print(name, "scorable, reference sample, routed, diagnostic, total measurements",
          len(data["i"]), *(int(mask.sum()) for mask in masks), len(selected), flush=True)
    todo = []
    for start in range(0, len(selected), 1000):
        keys = selected[start:start+1000].tolist()
        path = folder/f"part-{start:06}.tsv"
        if path.exists() and path.with_suffix(".sha256").exists():
            records.update((r["index"], r) for r in load_block(path, keys))
        else:
            todo.append((keys, path))
    if todo:
        started = time.monotonic()
        with worker_pool(name, panel, result, data, workers) as pool:
            for order, (keys, path) in enumerate(todo):
                rows = pool.map(partial(inspect, background=True), keys, chunksize=4)
                tmp = path.with_suffix(f".{os.getpid()}.tmp")
                write(tmp, rows)
                tmp.replace(path)
                path.with_suffix(".sha256").write_text(digest(path)+"\n")
                records.update((r["index"], r) for r in load_block(path, keys))
                if order % 5 == 0 or order == len(todo)-1:
                    print(name, len(records), "completed after", round(time.monotonic()-started),
                          "seconds", flush=True)
    return dict(sorted(records.items()))
