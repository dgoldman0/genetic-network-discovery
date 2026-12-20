"""Explore indirect relationships without modifying a network."""
import argparse
from pathlib import Path
import sqlite3

from ..model import Panel, decode, encode
from ..workflow import export
from .search import report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("panel", type=Path)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--evidence", type=Path, help="release-bound family records in JSON Lines")
    cli.add_argument("--state", type=Path, help="existing network register, read only")
    cli.add_argument("--hide", nargs=2, action="append", default=[], metavar=("X","Y"))
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--via", help="middle person or '*' for every middle person")
    group.add_argument("--between", nargs=2, metavar=("A","C"))
    group.add_argument("--trio", nargs=3, metavar=("A","B","C"))
    args = vars(cli.parse_args())
    try:
        panel = Panel.read(args.pop("panel"))
        path = args.pop("evidence")
        out = args.pop("out")
        records = [decode(line) for line in path.read_text(encoding="utf8").splitlines()] if path else []
        result = report(panel, records=records, **args)
        export(result, out)
        print(encode(result["summary"][0][0]))
    except (ValueError, OSError, TypeError, KeyError, sqlite3.Error) as error:
        cli.error(str(error))


if __name__ == "__main__":
    main()
