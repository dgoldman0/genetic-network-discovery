"""Compare reported Y and mitochondrial observations without altering the panel."""
import argparse
import sqlite3
from pathlib import Path

from .. import __version__
from ..chronology import read_dates
from ..model import Panel, encode, require
from ..workflow import export
from . import read, report, sweep
from .evidence import SYSTEMS


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--version", action="version", version=f"genetic-network-discovery {__version__}")
    cli.add_argument("panel", type=Path)
    cli.add_argument("lineages", type=Path, help="lineage observations or a union mapping in JSON Lines")
    query = cli.add_mutually_exclusive_group(required=True)
    query.add_argument("--start", help="historical person or public participant")
    query.add_argument("--trio", nargs=3, metavar=("A", "B", "C"), help="review historical pedigrees")
    query.add_argument("--sweep", action="store_true", help="enumerate compatible pairs across the panel")
    cli.add_argument("--system", choices=SYSTEMS, help="default: both systems")
    cli.add_argument("--backward", action="store_true", help="search for potentially earlier historical people")
    cli.add_argument("--backward-by", choices=("mean", "birth", "burial"), default="mean",
                     help="panel means (default) or possible order using inclusive calendar bounds")
    cli.add_argument("--labels-only", action="store_true", help="compare reported text without tree inference")
    cli.add_argument("--max-gap", type=int, help="maximum calendar birth-range gap in years (--sweep only)")
    cli.add_argument("--exact-only", action="store_true", help="retain exact branch/label matches only (--sweep only)")
    cli.add_argument("--cross-panel", action="store_true",
                     help="retain pairs from disjoint multi-panel or union networks only (--sweep only)")
    cli.add_argument("--projection", type=Path, help="optional release-bound reference tree comparison")
    cli.add_argument("--source", nargs=3, action="append", default=[],
                     metavar=("NETWORK", "PANEL", "LINEAGES"), help="one input of a reviewed union")
    cli.add_argument("--evidence", type=Path, help="pedigree evidence including identity holds")
    cli.add_argument("--dates", type=Path, help="reviewed calendar overrides")
    cli.add_argument("--hide", nargs=2, action="append", default=[], metavar=("X", "Y"))
    cli.add_argument("--state", type=Path, help="existing register, read only")
    cli.add_argument("--out", type=Path, required=True, help="new directory for the report")
    args = cli.parse_args()
    try:
        require(args.backward or args.backward_by == "mean", "--backward-by requires --backward")
        sources = {}
        for name, panel, calls in args.source:
            require(name not in sources, "Repeated source panel")
            sources[name] = (Panel.read(panel), read(calls))
        if args.sweep:
            require(not args.backward, "--backward cannot be combined with --sweep")
            tables = sweep(Panel.read(args.panel), read(args.lineages),
                           projection=read(args.projection) if args.projection else None,
                           sources=sources, system=args.system, labels_only=args.labels_only,
                           records=read(args.evidence) if args.evidence else (),
                           dates=read_dates(args.dates), state=args.state, hide=args.hide,
                           max_gap=args.max_gap, exact_only=args.exact_only,
                           cross_panel=args.cross_panel)
            export(tables, args.out)
            summary = tables["summary"][0][0]
            print(encode({k: v for k, v in summary.items() if not k.endswith("_sha256")
                          and k not in ("hidden", "systems") and v is not None}
                         | dict(system=args.system or "both")))
        else:
            require(args.max_gap is None and not args.exact_only and not args.cross_panel,
                    "--max-gap, --exact-only and --cross-panel require --sweep")
            tables = report(Panel.read(args.panel), read(args.lineages), start=args.start, trio=args.trio,
                            projection=read(args.projection) if args.projection else None,
                            sources=sources, system=args.system, backward=args.backward, backward_by=args.backward_by,
                            labels_only=args.labels_only, records=read(args.evidence) if args.evidence else (),
                            dates=read_dates(args.dates), state=args.state, hide=args.hide)
            export(tables, args.out)
            summary = tables["summary"][0][0]
            print(encode({k: v for k, v in summary.items() if not k.endswith("_sha256")
                          and k not in ("hidden", "systems", "trio") and v is not None}
                         | dict(trio=args.trio, system=args.system or "both")))
    except (ValueError, TypeError, KeyError, OSError, sqlite3.Error) as error:
        cli.error(str(error))


if __name__ == "__main__":
    main()
