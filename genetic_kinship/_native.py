"""Build the two C++17 forward recursions in caller-owned temporary storage."""
import ctypes as ct
from pathlib import Path
import subprocess

import numpy as np

INTS = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
NUMS = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")


def forward(tmp, name, arrays, result=None):
    source = Path(__file__).with_name(name + ".cpp")
    library = Path(tmp) / (name + ".so")
    subprocess.run(["g++", "-shared", "-fPIC", "-O3", "-std=c++17",
                    str(source), "-o", str(library)], check=True)
    fn = ct.CDLL(str(library)).forward
    fn.argtypes = [ct.c_int] * 3 + arrays
    fn.restype = result
    return fn
