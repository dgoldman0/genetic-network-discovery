"""AMD HIP runtime bindings for the optional prescreen counter."""
from __future__ import annotations

import ctypes as C
import os
from pathlib import Path

if __package__:
    from .prescreen_gpu import GpuCounter, _check, _compile
else:
    from prescreen_gpu import GpuCounter, _check, _compile


def _library(name: str) -> C.CDLL:
    root = Path(os.environ.get("ROCM_PATH", "/opt/rocm"))
    path = root / "lib" / name
    try:
        return C.CDLL(str(path) if path.is_file() else name)
    except OSError as exc:
        raise RuntimeError(
            f"ROCm counting requires {name}. Set ROCM_PATH to the ROCm installation "
            f"or use --count-backend numpy. {exc}"
        ) from exc


class RocmCounter(GpuCounter):
    def _initialize(self, stack) -> None:
        hip = _library("libamdhip64.so")
        _check(hip.hipInit, 0)
        _check(hip.hipSetDevice, 0)
        # HIPRTC targets the active device when no architecture is supplied.
        code = _compile(_library("libhiprtc.so"), "hiprtc", "Code", b"-O3")
        self._load_module(stack, code, hip.hipModuleLoadData, hip.hipModuleUnload,
                          hip.hipModuleGetFunction)
        self._mem_info = hip.hipMemGetInfo
        self._allocate = hip.hipMalloc
        self._free = hip.hipFree
        self._launch_kernel = hip.hipModuleLaunchKernel
        self._copy = hip.hipMemcpy

    def _upload(self, dst, src, size) -> None:
        _check(self._copy, dst, src, size, 1)

    def _download(self, dst, src, size) -> None:
        _check(self._copy, dst, src, size, 2)
