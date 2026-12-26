"""Pseudo-haploid CUDA counting with the shared GPU runtime."""
if __package__:
    from .prescreen_gpu import CudaCounter
else:
    from prescreen_gpu import CudaCounter

__all__ = ["CudaCounter"]
