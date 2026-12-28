"""Preview a selection or advance the local register of public comparisons."""
import argparse
from pathlib import Path
import sqlite3

from .automation import advance
from .engine import DEFAULT_PEER_THRESHOLD
from .concordance import calibrate_concordance, concordance
from .coordinator import coordinate
from .continuity import MINIMA, blocks_from, calibrate
from . import __version__
from .model import Panel, decode, encode, require
from .placement import placements
from .reconsider import review
from .workflow import export, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=f"genetic-network-discovery {__version__}")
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
        cmd.add_argument("--peer-threshold", type=int, default=DEFAULT_PEER_THRESHOLD,
                         help="prefer proposals with at least this many peers (default %(default)s)")
        cmd.add_argument("--state", type=Path, help="shared SQLite register, omit for a preview")
        cmd.add_argument("--returns", type=Path, help="public measurement records in JSON Lines format")
        cmd.add_argument("--observations", type=Path, help="directory of complete whole-pair measurements")
        cmd.add_argument("--min-tract-cm",
                         help="minimum autosomal tract length in cM for returns and observations (default 12)")
        cmd.add_argument("--rounds", type=int, help="maximum automatic batches, default one")
        cmd.add_argument("--max-pairs",type=int,help="total unique pair selections per worker invocation")
        cmd.add_argument("--seconds",type=float,help="total worker time budget in seconds")
        cmd.add_argument("--worker",nargs=argparse.REMAINDER,help="last argument, executable and optional arguments")
    check = sub.add_parser("calibrate", help="test placement against matched reassignments")
    check.add_argument("panel",type=Path)
    check.add_argument("--blocks",type=Path,required=True,help="TSV columns block and person")
    check.add_argument("--out",type=Path,required=True)
    check.add_argument("--state",type=Path,help="existing register to read without issuing work")
    check.add_argument("--minima",nargs="+",default=MINIMA)
    check.add_argument("--seed",type=int,default=1348)
    check.add_argument("--draws",type=int,default=9999)
    conc = sub.add_parser("concordance", help="evaluate dual-carrier same-locus concordance (read-only)")
    conc.add_argument("panel", type=Path)
    conc.add_argument("--out", type=Path, help="new directory for tables")
    conc.add_argument("--state", type=Path, help="existing register to read without issuing work")
    conc.add_argument("--minimum", help="minimum overlap length in cM when enumerating without --blocks")
    conc.add_argument("--bin-cm", default="10", help="locus bin width in cM (default 10)")
    conc.add_argument("--exclude", nargs="+", default=(), help="historical people to exclude symmetrically")
    conc.add_argument("--blocks", type=Path, help="TSV columns block and person for matched reassignment")
    conc.add_argument("--minima", nargs="+", default=None, help="overlap thresholds in cM for --blocks calibration")
    conc.add_argument("--seed", type=int, default=1348)
    conc.add_argument("--draws", type=int, default=9999)
    conc.add_argument("--movable-only", action="store_true", help="restrict --blocks calibration to blocks of size >= 2")
    conc.add_argument("--any-chrom-control", action="store_true", help="include an any-chromosome specificity control with --blocks")
    check = sub.add_parser("reconsider", help="review missing historical pairs without issuing work")
    check.add_argument("panel", type=Path)
    check.add_argument("--methods", type=Path, required=True, help="JSON object of versions and required modes")
    check.add_argument("--state", type=Path, help="existing register to read")
    check.add_argument("--evidence", type=Path, help="archived external calls as JSON lines")
    check.add_argument("--limit", type=int, default=6, help="number of leading pairs to review")
    check.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.out:
            require(not args.out.exists(), "Choose an unused output directory")
            if args.state:
                require(not args.state.resolve().is_relative_to(args.out.resolve()), "Store state separately")
        panel = Panel.read(args.panel)
        if args.mode == "calibrate":
            result = calibrate(panel,blocks_from(args.blocks),state=args.state,minima=args.minima,
                               draws=args.draws,seed=args.seed)
        elif args.mode == "concordance":
            if args.blocks is not None:
                require(args.minimum is None, "Use --minima rather than --minimum with --blocks")
                minima = MINIMA if args.minima is None else args.minima
                result = calibrate_concordance(
                    panel, blocks_from(args.blocks), state=args.state, minima=minima,
                    draws=args.draws, seed=args.seed, movable_only=args.movable_only,
                    exclude=args.exclude, any_chrom_control=args.any_chrom_control,
                    bin_cm=args.bin_cm,
                )
            else:
                require(
                    args.minima is None and not args.movable_only and not args.any_chrom_control,
                    "--minima, --movable-only, and --any-chrom-control require --blocks",
                )
                result = concordance(
                    panel, state=args.state, minimum=args.minimum,
                    exclude=args.exclude, bin_cm=args.bin_cm,
                )
        elif args.mode == "reconsider":
            methods = decode(args.methods.read_text(encoding="utf-8"))
            lines = args.evidence.read_text(encoding="utf-8").splitlines() if args.evidence else []
            result = review(panel, methods=methods, state=args.state, limit=args.limit,
                            records=(decode(line) for line in lines))
        elif args.mode == "placements":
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
    if args.worker is not None:
        require(args.observations is not None and args.returns is None and args.rounds is not None
                and args.max_pairs is not None and args.seconds is not None,
                "Worker requires --observations, --rounds, --max-pairs and --seconds without --returns")
        return coordinate(panel, state=args.state, observations=args.observations, worker=args.worker,
                          rounds=args.rounds, max_pairs=args.max_pairs, seconds=args.seconds,
                          root=getattr(args,"root",None),person=getattr(args,"participant",None),limit=args.limit,
                          min_tract_cm=args.min_tract_cm, peer_threshold=args.peer_threshold)
    require(args.max_pairs is None and args.seconds is None,"Explicit budgets require --worker")
    records = [decode(x) for x in args.returns.read_text(encoding="utf-8").splitlines()] if args.returns else []
    options = dict(root=getattr(args, "root", None), person=getattr(args, "participant", None),
                   limit=args.limit, state=args.state, returns=records, min_tract_cm=args.min_tract_cm, peer_threshold=args.peer_threshold)
    if args.observations is None:
        require(args.rounds is None, "--rounds requires --observations")
        return run(panel, **options)
    return advance(panel, observations=args.observations,
                   rounds=1 if args.rounds is None else args.rounds, **options)


if __name__ == "__main__":
    main()
