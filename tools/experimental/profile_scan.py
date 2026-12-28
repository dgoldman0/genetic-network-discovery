"""Compatibility entry point for tools.profile_scan."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "profile_scan")
