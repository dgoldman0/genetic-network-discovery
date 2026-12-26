"""Reuse the genotype-only global background on one unchanged panel."""
from dataclasses import dataclass
from hashlib import sha256
import json
import os
from tempfile import NamedTemporaryFile
from zipfile import BadZipFile

import numpy as np

from . import IMPLEMENTATION


@dataclass
class Fitted:
    predictions: np.ndarray
    variance: np.ndarray
    reason: np.ndarray
    flat_trigger: np.ndarray
    members: list
    nodes: list
    iterations: list
    quality: list
    agreement: list
    branches: list
    consensus: dict


def _read(path, key, n):
    with path.open("rb") as source, np.load(source, allow_pickle=False) as data:
        if str(data["key"]) != key:
            raise ValueError("Global fit belongs to different inputs or code. Use a fresh fit cache.")

        def array(name, shape, dtype):
            value = data[name]
            if value.shape != shape or value.dtype != dtype:
                raise ValueError(f"Invalid fit cache array: {name}")
            return value

        info = json.loads(data["diagnostics"].tobytes())
        consensus = {k: np.asarray(v, dtype=float) for k, v in info.pop("consensus").items()}
        return Fitted(array("predictions", (3, 2, n, n), float),
                      array("variance", (2, n, n), float),
                      array("reason", (n, n), np.uint8),
                      array("flat_trigger", (n, n), bool), consensus=consensus, **info)


def cached_fit(path, panel_key, sums, estimate):
    """Bind to the ordered panel, exact fold statistics and implementation."""
    h = sha256((IMPLEMENTATION + panel_key + str((sums.shape, sums.dtype))).encode())
    for fold in sums:
        h.update(np.ascontiguousarray(fold).view(np.uint8))
    key = h.hexdigest()
    if path.exists():
        try:
            return _read(path, key, sums.shape[-1])
        except (BadZipFile, KeyError, TypeError, AttributeError, EOFError) as exc:
            raise ValueError("Invalid global fit cache") from exc
    result = estimate(sums)
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays = {k: v for k, v in vars(result).items() if isinstance(v, np.ndarray)}
    info = {k: v for k, v in vars(result).items() if k not in arrays}
    info["consensus"] = {k: v.tolist() for k, v in result.consensus.items()}
    diagnostics = json.dumps(info, separators=(",", ":")).encode()
    # A reader must never see a partial fit or lose an existing file.
    with NamedTemporaryFile(dir=path.parent) as temp:
        np.savez(temp, key=key, diagnostics=np.frombuffer(diagnostics, np.uint8), **arrays)
        temp.flush()
        os.link(temp.name, path)
    return result
