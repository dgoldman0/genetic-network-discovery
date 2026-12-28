"""Compatibility entry point for tools.experimental.snowball."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "experimental.snowball")
