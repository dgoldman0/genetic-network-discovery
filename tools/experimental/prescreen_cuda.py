"""NVIDIA CUDA driver and runtime compiler bindings for the prescreen counter."""
from __future__ import annotations

import ctypes as C
from ctypes.util import find_library
from importlib import metadata
import os
from pathlib import Path

if __package__:
    from .prescreen_gpu import GpuCounter, _check, _compile
else:
    from prescreen_gpu import GpuCounter, _check, _compile


def _nvrtc_paths():
    for key in ("CUDA_PATH", "CUDA_HOME"):
        if os.environ.get(key):
            yield Path(os.environ[key]) / "lib64" / "libnvrtc.so"
    yield "libnvrtc.so"
    installed = find_library("nvrtc")
    if installed:
        yield installed
    yield Path("/usr/local/cuda/lib64/libnvrtc.so")
    # NVIDIA also distributes the shared library in runtime-only wheels.
    for package in ("nvidia-cuda-nvrtc", "nvidia-cuda-nvrtc-cu12", "nvidia-cuda-nvrtc-cu11"):
        try:
            dist = metadata.distribution(package)
        except metadata.PackageNotFoundError:
            continue
        for entry in dist.files or ():
            if entry.name.startswith("libnvrtc.so."):
                yield dist.locate_file(entry)


def _nvrtc() -> C.CDLL:
    for path in _nvrtc_paths():
        try:
            rtc = C.CDLL(str(path))
        except OSError:
            continue
        # NVRTC opens its builtins by soname during compilation. Wheel and
        # custom toolkit directories may be outside the loader search path.
        if isinstance(path, Path):
            for lib in path.parent.glob("libnvrtc-builtins.so.*"):
                rtc._builtins = C.CDLL(str(lib))
                break
        return rtc
    raise RuntimeError("CUDA counting requires libnvrtc.so. Set CUDA_PATH to the CUDA toolkit "
                       "or use --count-backend numpy.")


class CudaCounter(GpuCounter):
    def _initialize(self, stack) -> None:
        try:
            cuda = C.CDLL("libcuda.so.1")
        except OSError as exc:
            raise RuntimeError("CUDA counting requires the NVIDIA driver (libcuda.so.1). "
                               f"Install the driver or use --count-backend numpy. {exc}") from exc
        _check(cuda.cuInit, 0)
        device = C.c_int()
        _check(cuda.cuDeviceGet, C.byref(device), 0)
        # Share the primary context, restoring the caller's context on exit.
        context = C.c_void_p()
        _check(cuda.cuDevicePrimaryCtxRetain, C.byref(context), device)
        stack.callback(_check, cuda.cuDevicePrimaryCtxRelease_v2, device)
        _check(cuda.cuCtxPushCurrent_v2, context)
        stack.callback(_check, cuda.cuCtxPopCurrent_v2, C.byref(context))

        major, minor = C.c_int(), C.c_int()
        _check(cuda.cuDeviceComputeCapability, C.byref(major), C.byref(minor), device)
        arch = f"--gpu-architecture=compute_{major.value}{minor.value}".encode()
        code = _compile(_nvrtc(), "nvrtc", "PTX", arch)
        self._load_module(stack, code, cuda.cuModuleLoadData, cuda.cuModuleUnload,
                          cuda.cuModuleGetFunction)
        self._mem_info = cuda.cuMemGetInfo_v2
        self._allocate = cuda.cuMemAlloc_v2
        self._free = cuda.cuMemFree_v2
        self._launch_kernel = cuda.cuLaunchKernel
        self._htod = cuda.cuMemcpyHtoD_v2
        self._dtoh = cuda.cuMemcpyDtoH_v2

    def _upload(self, dst, src, size) -> None:
        _check(self._htod, dst, src, size)

    def _download(self, dst, src, size) -> None:
        _check(self._dtoh, dst, src, size)
