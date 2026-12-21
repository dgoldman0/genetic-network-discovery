"""Compare reported Y and mitochondrial observations without altering the panel."""
import argparse
import sqlite3
from pathlib import Path

from .. import __version__
from ..chronology import read_dates
from ..model import Panel, encode, require
from ..workflow import export
from . import read, report
from .evidence import SYSTEMS


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--version", action="version", version=f"genetic-network-discovery {__version__}")
    cli.add_argument("panel", type=Path)
    cli.add_argument("lineages", type=Path, help="lineage observations or a union mapping in JSON Lines")
    query = cli.add_mutually_exclusive_group(required=True)
    query.add_argument("--start", help="historical person or public participant")
    query.add_argument("--trio", nargs=3, metavar=("A", "B", "C"), help="review historical pedigrees")
    cli.add_argument("--system", choices=SYSTEMS, help="default: both systems")
    cli.add_argument("--backward", action="store_true", help="equal or earlier historical means only")
    cli.add_argument("--labels-only", action="store_true", help="compare reported text without tree inference")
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
        sources = {}
        for name, panel, calls in args.source:
            require(name not in sources, "Repeated source panel")
            sources[name] = (Panel.read(panel), read(calls))
        tables = report(Panel.read(args.panel), read(args.lineages), start=args.start, trio=args.trio,
                        projection=read(args.projection) if args.projection else None,
                        sources=sources, system=args.system, backward=args.backward,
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
