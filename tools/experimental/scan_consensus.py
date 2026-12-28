"""Compatibility entry point for tools.scan_consensus."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "scan_consensus")
