"""Use the shared standalone GPU code from the checkout or installed wheel."""

from adaptive_kinship.gpu import _layout, _tile_edge
from adaptive_kinship.gpu_cuda import CudaCounter
from adaptive_kinship.gpu_rocm import RocmCounter

__all__ = ["CudaCounter", "RocmCounter"]
