"""Compatibility entry point for tools.format_network."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "format_network")
