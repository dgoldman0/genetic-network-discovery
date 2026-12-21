"""Check the registered four-person study or verify a new simulation."""
from pathlib import Path

from registered.replay import check


if __name__ == "__main__":
    check(Path(__file__).resolve().parent)
