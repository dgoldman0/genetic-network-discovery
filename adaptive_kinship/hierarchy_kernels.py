"""Optional fused row loops for large population fits on the CPU."""
import ctypes
from functools import lru_cache
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


@lru_cache(maxsize=1)
def _load():
    source = Path(__file__).with_suffix(".c")
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"hierarchy.so"
        try:
            subprocess.run(["gcc", "-std=c99", "-shared", "-fPIC", "-O3", "-march=native",
                            "-ffp-contract=off", "-fopenmp", str(source), "-o", str(path)],
                           check=True, capture_output=True)
            lib = ctypes.CDLL(str(path))
        except (OSError, subprocess.CalledProcessError):
            # Keep the NumPy estimator usable without a compiler or OpenMP.
            return None
    integer = ctypes.c_int
    indices = np.ctypeslib.ndpointer(dtype=np.int64, ndim=1, flags="C_CONTIGUOUS")
    array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    lib.project.argtypes = [integer, integer, indices] + [array]*5 + [integer]
    lib.residual.argtypes = [integer] + [array]*4 + [ctypes.c_double, integer]
    lib.update.argtypes = [integer] + [array]*5 + [integer, integer]
    lib.project.restype = lib.residual.restype = lib.update.restype = None
    return lib


def kernels(value, weight):
    n = len(value)
    if not 1024 <= n < 2**31 or any(a.shape != (n, n) or not a.flags.c_contiguous
                                     or a.dtype != np.float64 for a in (value, weight)):
        return None
    return _load()


def threads():
    try:
        return max(1, min(16, int(os.environ.get("OMP_NUM_THREADS", "1").split(",")[0])))
    except ValueError:
        return 1
