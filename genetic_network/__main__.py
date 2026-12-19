"""Preview a selection or advance the local register of public comparisons."""
import argparse
from pathlib import Path
import sqlite3

from .automation import advance
from .model import Panel, decode, encode, require
from .placement import placements
from .workflow import export, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    for mode in ("expand", "place", "placements"):
        cmd = sub.add_parser(mode)
        cmd.add_argument("panel", type=Path)
        cmd.add_argument("--out", type=Path, help="new directory for tables")
        if mode == "placements":
            cmd.add_argument("--state", type=Path, help="existing register to read without issuing work")
            continue
        if mode == "expand":
            cmd.add_argument("--root", help="one historical origin, default all registered origins")
        else:
            cmd.add_argument("participant", help="one public modern row in the panel")
        cmd.add_argument("--limit", type=int, default=6, help="maximum requests including pending work")
        cmd.add_argument("--state", type=Path, help="shared SQLite register, omit for a preview")
        cmd.add_argument("--returns", type=Path, help="public measurement records in JSON Lines format")
        cmd.add_argument("--observations", type=Path, help="directory of complete whole-pair measurements")
        cmd.add_argument("--rounds", type=int, help="maximum automatic batches, default one")
    args = parser.parse_args()
    try:
        if args.out:
            require(not args.out.exists(), "Choose an unused output directory")
            if args.state:
                require(not args.state.resolve().is_relative_to(args.out.resolve()), "Store state separately")
        panel = Panel.read(args.panel)
        if args.mode == "placements":
            result = placements(panel, state=args.state)
        else:
            result = search(panel, args)
        if args.out:
            export(result, args.out)
        print(encode(result["summary"][0][0]))
        if not args.out and "queue" in result:
            for r in result["queue"][0]:
                print(encode(r))
    except (ValueError, KeyError, TypeError, OSError, sqlite3.Error) as e:
        parser.error(str(e))


def search(panel, args):
    records = [decode(x) for x in args.returns.read_text(encoding="utf-8").splitlines()] if args.returns else []
    options = dict(root=getattr(args, "root", None), person=getattr(args, "participant", None),
                   limit=args.limit, state=args.state, returns=records)
    if args.observations is None:
        require(args.rounds is None, "--rounds requires --observations")
        return run(panel, **options)
    return advance(panel, observations=args.observations,
                   rounds=1 if args.rounds is None else args.rounds, **options)


if __name__ == "__main__":
    main()
