"""Check the registered fifth-relative study or verify a new simulation."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from registered.replay import check


if __name__ == "__main__":
    check(HERE)
