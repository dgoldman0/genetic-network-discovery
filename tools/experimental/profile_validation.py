"""Compatibility entry point for tools.profile_validation."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "profile_validation")
