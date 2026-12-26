"""Shared CUDA and HIP packing, tiled counting and device storage."""
from __future__ import annotations

from contextlib import ExitStack, nullcontext
import ctypes as C
from pathlib import Path

import numpy as np


def counter(backend="numpy", memory_mib=None):
    """Select diploid counting. CPU runs never touch the device libraries."""
    if backend == "numpy":
        if memory_mib is not None:
            raise ValueError("--gpu-memory-mib requires a GPU backend")
        return nullcontext(None)
    if backend == "cuda":
        from .gpu_cuda import CudaCounter as Device
    elif backend == "rocm":
        from .gpu_rocm import RocmCounter as Device
    else:
        raise ValueError(f"Unknown count backend: {backend}")
    return Device(2048 if memory_mib is None else memory_mib, diploid=True)


def _check(fn, *args) -> None:
    status = fn(*args)
    if status:
        raise RuntimeError(f"{fn.__name__} failed with status {status}")


def _compile(rtc: C.CDLL, prefix: str, output: str, option: bytes, diploid: bool) -> C.Array:
    """Compile the same kernel to HIP device code or CUDA PTX."""
    def api(name):
        return getattr(rtc, prefix + name)

    source = Path(__file__).with_name("gpu_counts.hip")
    code = (b"#define DIPLOID 1\n" if diploid else b"") + source.read_bytes()
    program = C.c_void_p()
    _check(api("CreateProgram"), C.byref(program), code,
           source.name.encode(), 0, None, None)
    try:
        options = (C.c_char_p * 1)(option)
        status = api("CompileProgram")(program, len(options), options)
        size = C.c_size_t()
        if status:
            _check(api("GetProgramLogSize"), program, C.byref(size))
            log = C.create_string_buffer(size.value)
            _check(api("GetProgramLog"), program, log)
            raise RuntimeError(
                f"{prefix.upper()} compilation failed ({status}): {log.value.decode(errors='replace')}"
            )
        _check(api("Get" + output + "Size"), program, C.byref(size))
        code = C.create_string_buffer(size.value)
        _check(api("Get" + output), program, code)
        return code
    finally:
        _check(api("DestroyProgram"), C.byref(program))


def _layout(q: int, n: int, sites: int) -> tuple[int, list[int]]:
    """Aligned offsets for reusable raw calls, two packed inputs and two outputs."""
    packed = 8 * ((sites + 31) // 32)
    sizes = (max(q, n) * sites, q * packed, n * packed, 4 * q * n, 4 * q * n)
    size, offsets = 0, []
    for length in sizes:
        offsets.append(size)
        size += (length + 255) // 256 * 256
    return size, offsets


def _tile_edge(q: int, n: int, sites: int, budget: int) -> int:
    """Fit both row dimensions to the budget and the pack kernel's grid limit."""
    lo, hi = 0, min(max(q, n), 65535)
    while lo < hi:
        edge = (lo + hi + 1) // 2
        size, _ = _layout(min(q, edge), min(n, edge), sites)
        if size <= budget:
            lo = edge
        else:
            hi = edge - 1
    if not lo:
        raise RuntimeError("Insufficient free GPU memory for a single comparison")
    # Avoid partial 64 x 64 kernel blocks except at the panel boundaries.
    if 64 <= lo < max(q, n):
        return lo // 64 * 64
    return lo


class GpuCounter:
    """One device context, compiled module and bounded workspace per screen.

    Subclasses bind the driver calls in _initialize and implement the two
    transfer directions. Both drivers use the same kernel launch convention.
    """

    def __init__(self, memory_mib: int = 2048, *, diploid: bool = False) -> None:
        if memory_mib <= 0:
            raise ValueError("GPU memory limit must be positive")
        self._limit = memory_mib * 1024**2
        self.diploid = diploid
        self._stack = ExitStack()
        self._base = C.c_void_p()
        self.workspace_bytes = 0

    def __enter__(self) -> GpuCounter:
        with ExitStack() as stack:
            self._initialize(stack)
            free, total = C.c_size_t(), C.c_size_t()
            _check(self._mem_info, C.byref(free), C.byref(total))
            self.budget_bytes = min(self._limit, free.value // 2)
            stack.callback(self._release)
            self._stack = stack.pop_all()
        return self

    def _load_module(self, stack, code, load, unload, get_function) -> None:
        module = C.c_void_p()
        _check(load, C.byref(module), code)
        stack.callback(_check, unload, module)
        self.pack, self.count = C.c_void_p(), C.c_void_p()
        _check(get_function, C.byref(self.pack), module, b"pack")
        _check(get_function, C.byref(self.count), module, b"count_pairs")

    def __exit__(self, *exc) -> None:
        self._stack.close()

    def _release(self) -> None:
        if self.workspace_bytes:
            _check(self._free, self._base)
            self.workspace_bytes = 0

    def _reserve(self, size: int, offsets: list[int]) -> list[C.c_void_p]:
        if size > self.workspace_bytes:
            self._release()
            _check(self._allocate, C.byref(self._base), C.c_size_t(size))
            self.workspace_bytes = size
        return [C.c_void_p(self._base.value + offset) for offset in offsets]

    def _launch(self, kernel, grid, block, *values) -> None:
        args = [C.c_int(v) if isinstance(v, int) else v for v in values]
        params = (C.c_void_p * len(args))(*(C.addressof(v) for v in args))
        _check(self._launch_kernel, kernel, *grid, 1, *block, 1, 0, None, params, None)

    def _pack(self, calls, raw, packed) -> None:
        rows, sites = calls.shape
        host = np.ascontiguousarray(calls)
        self._upload(raw, C.c_void_p(host.ctypes.data), C.c_size_t(host.nbytes))
        self._launch(self.pack, ((sites + 255) // 256, rows), (256, 1), raw, packed, rows, sites)

    def _tile(self, left, right, step, buffers, diagonal, outputs) -> None:
        q, m = left.shape
        n = len(right)
        raw, a, b, ov, diff = buffers
        for start in range(0, m, step):
            end = min(start + step, m)
            self._pack(left[:, start:end], raw, a)
            if not diagonal:
                self._pack(right[:, start:end], raw, b)
            self._launch(self.count, ((n + 63) // 64, (q + 63) // 64), (16, 16),
                         a, a if diagonal else b, ov, diff, q, n, (end - start + 31) // 32,
                         int(start == 0))
        for out, device in zip(outputs, (ov, diff)):
            host = out if out.flags.c_contiguous else np.empty((q, n), dtype=np.float32)
            self._download(C.c_void_p(host.ctypes.data), device, C.c_size_t(host.nbytes))
            if host is not out:
                out[:] = host

    def __call__(self, left: np.ndarray, right: np.ndarray, chunk: int = 16384):
        """Return dense float32 counts, with only a tile resident on the GPU."""
        q, m = left.shape
        n, width = right.shape
        if left.dtype != np.uint8 or right.dtype != np.uint8 or m != width:
            raise ValueError("Expected uint8 calls on the same marker grid")
        # Diploid totals must also represent half units exactly.
        max_sites = 2**23 if self.diploid else 2**24
        if not (0 < chunk and 0 < m <= max_sites and min(q, n) > 0):
            raise ValueError("Unsupported GPU dimensions or chunk size")
        same = (left.ctypes.data == right.ctypes.data and left.shape == right.shape
                and left.strides == right.strides)
        step = min(chunk, 16384, m)
        edge = _tile_edge(q, n, step, self.budget_bytes)
        buffers = self._reserve(*_layout(min(q, edge), min(n, edge), step))
        result = np.empty((q, n), np.float32), np.empty((q, n), np.float32)
        for i in range(0, q, edge):
            rows = slice(i, i + edge)
            for j in range(0, i + 1 if same else n, edge):
                cols = slice(j, j + edge)
                self._tile(left[rows], right[cols], step, buffers, same and i == j,
                           (result[0][rows, cols], result[1][rows, cols]))
                if same and i != j:
                    for out in result:
                        out[cols, rows] = out[rows, cols].T
        return result
