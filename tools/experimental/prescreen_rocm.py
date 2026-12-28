"""Compatibility entry point for tools.prescreen_rocm."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "prescreen_rocm")
