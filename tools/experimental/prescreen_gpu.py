"""Use the shared standalone GPU code from the checkout or installed wheel."""
from pathlib import Path
import sys

root = Path(__file__).resolve().parent.parent.parent
checkout = (root / "adaptive_kinship" / "gpu.py").is_file()
if checkout:
    sys.path.insert(0, str(root))
try:
    from adaptive_kinship.gpu import _layout, _tile_edge
    from adaptive_kinship.gpu_cuda import CudaCounter
    from adaptive_kinship.gpu_rocm import RocmCounter
finally:
    if checkout:
        sys.path.pop(0)

__all__ = ["CudaCounter", "RocmCounter"]
