"""Pseudo-haploid ROCM counting with the shared GPU runtime."""
if __package__:
    from .prescreen_gpu import RocmCounter
else:
    from prescreen_gpu import RocmCounter

__all__ = ["RocmCounter"]
