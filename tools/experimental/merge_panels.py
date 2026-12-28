"""Compatibility entry point for tools.merge_panels."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "merge_panels")
