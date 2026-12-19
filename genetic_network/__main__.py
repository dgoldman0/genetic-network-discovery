"""Preview a selection or advance the local register of public comparisons."""
import argparse
from pathlib import Path
import sqlite3

from .model import Panel, decode, encode, require
from .workflow import export, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    for mode in ("expand", "place"):
        cmd = sub.add_parser(mode)
        cmd.add_argument("panel", type=Path)
        if mode == "expand":
            cmd.add_argument("--root", help="one historical origin, default all registered origins")
        else:
            cmd.add_argument("participant", help="one public modern row in the panel")
        cmd.add_argument("--limit", type=int, default=6, help="maximum requests including pending work")
        cmd.add_argument("--state", type=Path, help="shared SQLite register, omit for a preview")
        cmd.add_argument("--returns", type=Path, help="public measurement records in JSON Lines format")
        cmd.add_argument("--out", type=Path, help="new directory for tables")
    args = parser.parse_args()
    try:
        if args.out:
            require(not args.out.exists(), "Choose an unused output directory")
            if args.state:
                require(not args.state.resolve().is_relative_to(args.out.resolve()), "Store state separately")
        records = [decode(x) for x in args.returns.read_text(encoding="utf-8").splitlines()] if args.returns else []
        result = run(Panel.read(args.panel), root=getattr(args, "root", None),
                     person=getattr(args, "participant", None), limit=args.limit,
                     state=args.state, returns=records)
        if args.out:
            export(result, args.out)
        print(encode(result["summary"][0][0]))
        if not args.out:
            for r in result["queue"][0]:
                print(encode(r))
    except (ValueError, KeyError, TypeError, OSError, sqlite3.Error) as e:
        parser.error(str(e))


if __name__ == "__main__":
    main()
