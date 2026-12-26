"""Explore indirect relationships without modifying a network."""
import argparse
from pathlib import Path
import sqlite3

from .. import __version__
from ..model import Panel, decode, encode
from ..workflow import export
from .search import report
from .groups import report as groups
from ..chronology import read_dates
from .chains import dated_trio, report as chains
from .validation import TIERS


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--version", action="version", version=f"genetic-network-discovery {__version__}")
    cli.add_argument("panel", type=Path)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--evidence", type=Path, help="release-bound family records in JSON Lines")
    cli.add_argument("--state", type=Path, help="existing network register, read only")
    cli.add_argument("--hide", nargs=2, action="append", default=[], metavar=("X","Y"))
    cli.add_argument("--dates", type=Path, help="reviewed calendar TSV for chains, groups or trio")
    cli.add_argument("--max-intermediaries", help="chain depth, positive integer or all (default 2)")
    cli.add_argument("--steps", type=int, help="maximum generations per untyped arm (default 3)")
    cli.add_argument("--endpoints", nargs=2, help="restrict chains to a missing or hidden pair")
    cli.add_argument("--validation", type=Path, help="annotate chains and break route ties using pair reviews")
    cli.add_argument("--min-validation", choices=TIERS, help="require this tier on every step before search")
    cli.add_argument("--measurements", type=Path, help="release-bound whole-pair measurements TSV")
    cli.add_argument("--covariates", type=Path, help="optional family, stratum and marker counts TSV")
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--chains", action="store_true", help="rank missing pairs using dated paths")
    group.add_argument("--groups", nargs=2, help="compare the disconnected groups of two people")
    group.add_argument("--via", help="middle person or '*' for every middle person")
    group.add_argument("--between", nargs=2, metavar=("A","C"))
    group.add_argument("--trio", nargs=3, metavar=("A","B","C"))
    args = vars(cli.parse_args())
    validation = args.pop("validation")
    minimum = args.pop("min_validation")
    if minimum and not validation:
        cli.error("--min-validation requires --validation")
    if validation and not args["chains"]:
        cli.error("--validation requires --chains")
    try:
        panel = Panel.read(args.pop("panel"))
        path = args.pop("evidence")
        out = args.pop("out")
        records = [decode(line) for line in path.read_text(encoding="utf8").splitlines()] if path else []
        dates = read_dates(args.pop("dates"))
        maximum = args.pop("max_intermediaries")
        steps = args.pop("steps")
        endpoints = args.pop("endpoints")
        selected = args.pop("groups")
        pair_file, covariates = args.pop("measurements"), args.pop("covariates")
        if not selected and (pair_file or covariates):
            cli.error("Supply --groups with measurements or covariates")
        if selected:
            if not pair_file or maximum is not None or endpoints:
                cli.error("Group comparisons require --measurements and no chain options")
            result = groups(panel, groups=selected, measurements=pair_file, covariates=covariates,
                            records=records, state=args["state"], hide=args["hide"], dates=dates,
                            steps=steps if steps is not None else 3)
        elif args.pop("chains"):
            result = chains(panel, records=records, state=args["state"], hide=args["hide"],
                            dates=dates, maximum=None if maximum == "all" else int(maximum or 2),
                            steps=steps if steps is not None else 3, endpoints=endpoints,
                            validation=validation, min_validation=minimum)
        else:
            if maximum is not None or steps is not None or endpoints:
                cli.error("Use --chains with depth, steps or endpoints")
            if dates and not args["trio"]:
                cli.error("Use --chains or --trio with dates")
            result = report(panel, records=records, **args)
            if args["trio"]:
                dated_trio(panel,records,dates,args["trio"],result)
        export(result, out)
        print(encode(result["summary"][0][0]))
    except (ValueError, OSError, TypeError, KeyError, sqlite3.Error) as error:
        cli.error(str(error))


if __name__ == "__main__":
    main()
