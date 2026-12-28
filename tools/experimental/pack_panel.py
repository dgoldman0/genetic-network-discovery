"""Compatibility entry point for tools.pack_panel."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "pack_panel")
