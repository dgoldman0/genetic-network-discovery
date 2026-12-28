"""Compatibility entry point for tools.select_cohort."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "select_cohort")
