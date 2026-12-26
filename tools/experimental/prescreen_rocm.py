"""Optional ROCm counter for prescreen_global. No Python GPU packages required."""
from __future__ import annotations

import ctypes as C
from contextlib import ExitStack
import os
from pathlib import Path

import numpy as np


def _check(fn, *args) -> None:
    status = fn(*args)
    if status:
        raise RuntimeError(f"{fn.__name__} failed with status {status}")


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


def _compile() -> C.Array:
    rtc = _library("libhiprtc.so")
    source = Path(__file__).with_name("prescreen_counts.hip").read_bytes()
    program = C.c_void_p()
    _check(rtc.hiprtcCreateProgram, C.byref(program), source, b"prescreen_counts.hip", 0, None, None)
    try:
        # HIPRTC targets the active device when no architecture is supplied.
        options = (C.c_char_p * 1)(b"-O3")
        status = rtc.hiprtcCompileProgram(program, len(options), options)
        size = C.c_size_t()
        if status:
            _check(rtc.hiprtcGetProgramLogSize, program, C.byref(size))
            log = C.create_string_buffer(size.value)
            _check(rtc.hiprtcGetProgramLog, program, log)
            raise RuntimeError(f"HIPRTC compilation failed ({status}): {log.value.decode(errors='replace')}")
        _check(rtc.hiprtcGetCodeSize, program, C.byref(size))
        code = C.create_string_buffer(size.value)
        _check(rtc.hiprtcGetCode, program, code)
        return code
    finally:
        _check(rtc.hiprtcDestroyProgram, C.byref(program))


class RocmCounter:
    """Compile once per screen and reuse device storage across chromosomes."""

    def __init__(self) -> None:
        self.hip = _library("libamdhip64.so")
        self._buffers: dict[str, tuple[C.c_void_p, int]] = {}
        self._stack = ExitStack()

    def __enter__(self) -> RocmCounter:
        _check(self.hip.hipInit, 0)
        _check(self.hip.hipSetDevice, 0)
        module = C.c_void_p()
        _check(self.hip.hipModuleLoadData, C.byref(module), _compile())
        with ExitStack() as stack:
            stack.callback(_check, self.hip.hipModuleUnload, module)
            self.pack, self.count = C.c_void_p(), C.c_void_p()
            _check(self.hip.hipModuleGetFunction, C.byref(self.pack), module, b"pack")
            _check(self.hip.hipModuleGetFunction, C.byref(self.count), module, b"count_pairs")
            self._stack = stack.pop_all()
        return self

    def __exit__(self, *exc) -> None:
        self._stack.close()

    def _free(self, name: str) -> None:
        if name in self._buffers:
            ptr, _ = self._buffers.pop(name)
            _check(self.hip.hipFree, ptr)

    def _buffer(self, name: str, size: int) -> C.c_void_p:
        if name in self._buffers:
            ptr, capacity = self._buffers[name]
            if capacity >= size:
                return ptr
            self._free(name)
        else:
            self._stack.callback(self._free, name)
        ptr = C.c_void_p()
        _check(self.hip.hipMalloc, C.byref(ptr), C.c_size_t(size))
        self._buffers[name] = ptr, size
        return ptr

    def _launch(self, kernel, grid, block, *values) -> None:
        args = [C.c_int(v) if isinstance(v, int) else v for v in values]
        params = (C.c_void_p * len(args))(*(C.addressof(v) for v in args))
        _check(self.hip.hipModuleLaunchKernel, kernel, *grid, 1, *block, 1, 0, None, params, None)

    def _pack(self, name: str, calls: np.ndarray) -> C.c_void_p:
        rows, sites = calls.shape
        host = np.ascontiguousarray(calls)
        raw = self._buffer("calls", host.nbytes)
        packed = self._buffer(name, rows * ((sites + 31) // 32) * 8)
        _check(self.hip.hipMemcpy, raw, C.c_void_p(host.ctypes.data), C.c_size_t(host.nbytes), 1)
        self._launch(self.pack, ((sites + 255) // 256, rows), (256, 1), raw, packed, rows, sites)
        return packed

    def __call__(self, left: np.ndarray, right: np.ndarray, chunk: int = 16384):
        """Return the same two float32 count matrices as the NumPy counter."""
        q, m = left.shape
        n, width = right.shape
        if left.dtype != np.uint8 or right.dtype != np.uint8 or m != width:
            raise ValueError("Expected uint8 calls on the same marker grid")
        # The host interface stores integer totals as float32. Bound the count
        # by its exact integer range, and the pack grid by HIP's y dimension.
        if not (0 < chunk and 0 < m <= 2**24 and 0 < min(q, n) <= max(q, n) <= 65535):
            raise ValueError("Unsupported ROCm dimensions or chunk size")
        same = (left.ctypes.data == right.ctypes.data and left.shape == right.shape
                and left.strides == right.strides)
        size = q * n * 4
        ov = self._buffer("overlap", size)
        diff = self._buffer("mismatch", size)
        step = min(chunk, 16384)
        for start in range(0, m, step):
            end = min(start + step, m)
            a = self._pack("left", left[:, start:end])
            b = a if same else self._pack("right", right[:, start:end])
            self._launch(self.count, ((n + 63) // 64, (q + 63) // 64), (16, 16),
                         a, b, ov, diff, q, n, (end - start + 31) // 32, int(start == 0))
        result = np.empty((q, n), np.float32), np.empty((q, n), np.float32)
        for host, device in zip(result, (ov, diff)):
            _check(self.hip.hipMemcpy, C.c_void_p(host.ctypes.data), device, C.c_size_t(size), 2)
        return result
