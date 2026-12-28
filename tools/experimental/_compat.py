"""Load source commands from the same checkout as the original script."""
from importlib import import_module
from pathlib import Path
import runpy
import sys


def module_name(name):
    root = str(Path(__file__).resolve().parents[2])
    if root not in sys.path:
        sys.path.insert(0, root)
    return "tools." + name


def expose(alias, name):
    module = module_name(name)
    if alias == "__main__":
        runpy.run_module(module, run_name="__main__")
    else:
        sys.modules[alias] = import_module(module)
