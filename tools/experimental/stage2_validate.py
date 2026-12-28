"""Retain the original compact-cache behavior for existing command and main() calls."""
from importlib import import_module

if __package__:
    from ._compat import module_name
else:
    from _compat import module_name

_implementation = import_module(module_name("stage2_validate"))
__all__ = [name for name in vars(_implementation) if not name.startswith("_")]


def __getattr__(name):
    return getattr(_implementation, name)


def main(argv=None, *, load_bundle=None):
    return _implementation.main(argv, load_bundle=load_bundle, legacy=True)


if __name__ == "__main__":
    raise SystemExit(main())
