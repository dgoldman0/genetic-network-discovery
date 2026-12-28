"""Compatibility entry point for tools.poseidon_to_roster."""
if __package__:
    from ._compat import expose
else:
    from _compat import expose

expose(__name__, "poseidon_to_roster")
