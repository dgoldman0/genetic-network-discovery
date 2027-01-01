"""Compare inheritance histories with or without a Discovery panel."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from . import __version__, fit_path
from .markers import FIELDS


def load(path, ids, *, allow_unmarked=False):
    """Load only single-allele numeric arrays and explicit sample metadata."""
    with path.open("rb") as stream:
        digest = sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
        stream.seek(0)
        with np.load(stream, allow_pickle=False) as src:
            release = src["release"].item()
            people = src["people"].tolist()
            assays = src["assays"].tolist()
            stage = src["marker_stage"].item() if "marker_stage" in src else None
            data = {name: src[name] for name in FIELDS}
            if "bp" in src:
                data["bp"] = src["bp"]
    if (not isinstance(release, str) or not release.strip() or people != ids
            or not isinstance(assays, list) or len(assays) != len(ids)
            or not all(isinstance(x, str) and x.strip() for x in assays)):
        raise ValueError("Expected a release, ordered people and matching assays")
    if data["calls"].ndim != 2 or data["calls"].shape[1] != len(ids):
        raise ValueError("Expected one column of calls per listed person")
    if stage is None and allow_unmarked:
        print("Unmarked input. Spacing uses the supplied rows only. Rebuild previously "
              "spaced observations to recover omitted transversions.", file=sys.stderr)
        stage = "unspecified"
    elif stage != "unspaced":
        raise ValueError("Supply unspaced observations with marker_stage set to unspaced")
    return data, dict(release=release, assays=assays, marker_stage=stage,
                      observations_sha256=digest.hexdigest())


def path_start(ids, trio):
    if not 3 <= len(ids) <= 6 or len(set(ids)) != len(ids) or any(not x.strip() for x in ids):
        raise ValueError("Supply three to six distinct people")
    start = ids.index(trio[0]) if trio[0] in ids else -1
    if start < 0 or ids[start:start+3] != trio:
        raise ValueError("The trio must be consecutive and in path order")
    return start


def standalone(args, data, meta, start):
    """The operator supplies the parent–child assumptions without a network."""
    tables = fit_path(data, start)
    summary = dict(meta, assays=json.dumps(meta["assays"]), query=json.dumps(args.trio),
                   path=json.dumps(args.path or args.trio), path_status="review_only",
                   path_model="simple_parent_child", path_directions="hidden",
                   parent_child_links="assumed", network_checks="none")
    tables["summary"] = ([summary], None)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as tmp:
        folder = Path(tmp) / "results"
        folder.mkdir()
        for name, (rows, fields) in tables.items():
            with (folder / (name + ".tsv")).open("x", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        folder.rename(args.out)
    print("Assumed parent-child path, review only. No network checks.")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="genetic-kinship", description=__doc__)
    parser.add_argument("--version", action="version", version=f"genetic-kinship {__version__}")
    modes = parser.add_subparsers(dest="mode", required=True)
    path = modes.add_parser("path", help="Fit an assumed parent-child path without a network")
    network = modes.add_parser("network", help="Check a Discovery panel and fit a trio or reviewed path")
    network.add_argument("panel", type=Path)
    network.add_argument("--unordered", action="store_true",
                         help="Compare all three centres jointly, checking all recorded pairs")
    network.add_argument("--dates", type=Path, help="Reviewed calendar TSV for joint trio feasibility")
    network.add_argument("--evidence", type=Path, help="Panel-bound family roles and birth records")
    copies = modes.add_parser("copies", help="Compare local sharing patterns on one or more intervals")
    copies.add_argument("panel", type=Path)
    copies.add_argument("--people", nargs="+", required=True, help="Two to four people in observation order")
    copies.add_argument("--parent-child", action="store_true",
                        help="Also compare four people with a recorded parent and child first")
    copies.add_argument("--check-order", action="store_true",
                        help="With --parent-child, also check the two additional people in reverse order")
    copies.add_argument("--evidence", type=Path, help="Panel-bound family roles and identity holds")
    copies.add_argument("--split-bp", type=int, help="Compare the two sides of one window at this base")
    copies.add_argument("--observations", type=Path, required=True, help="Unspaced NPZ with bp positions")
    copies.add_argument("--out", type=Path, required=True, help="New output directory")
    region = copies.add_mutually_exclusive_group(required=True)
    region.add_argument("--window", nargs=3, action="append", metavar=("CHROM", "LO_CM", "HI_CM"))
    region.add_argument("--locus", nargs=2, metavar=("INVENTORY", "ID"), help="A Discovery locus")
    change = modes.add_parser("breakpoints", help="Review competing explanations for changes in sharing")
    change.add_argument("panel", type=Path)
    change.add_argument("--people", nargs="+", required=True,
                        help="Focal person and two or three partners, or three or four proposed carriers")
    change.add_argument("--evidence", type=Path, help="Panel-bound roles and identity holds")
    change.add_argument("--observations", type=Path, required=True, help="Unspaced NPZ with bp positions")
    change.add_argument("--out", type=Path, required=True, help="New output directory")
    choice = change.add_mutually_exclusive_group(required=True)
    choice.add_argument("--window", nargs=3, metavar=("CHROM", "LO_CM", "HI_CM"),
                        help="Compare changes of partner across this interval")
    choice.add_argument("--junction", nargs=2, metavar=("INVENTORY", "ID"),
                        help="Use a Discovery junction in focal, left, right order")
    choice.add_argument("--core", nargs=3, metavar=("CHROM", "LO_CM", "HI_CM"),
                        help="Follow possible carriers outward from a supplied shared core")
    choice.add_argument("--locus", nargs=2, metavar=("INVENTORY", "ID"),
                        help="Use a Discovery locus as the assumed shared core")
    for command in (path, network):
        command.add_argument("--trio", required=True, nargs=3, metavar=("A", "B", "C"))
        command.add_argument("--path", nargs="+", metavar="PERSON",
                             help="Ordered 4-6 person parent-child path containing the target trio")
        command.add_argument("--observations", required=True, type=Path,
                             help="Unspaced NPZ in path order, or trio order without --path")
        command.add_argument("--out", required=True, type=Path, help="New output directory")
    args = parser.parse_args(argv)
    if args.out.exists():
        parser.error("Use a fresh output directory")
    if args.mode in ("network", "path") and args.path and not 4 <= len(args.path) <= 6:
        parser.error("Supply a path of four to six distinct people")
    run = standalone
    if args.mode in ("network", "copies", "breakpoints"):
        if args.mode == "network" and args.path and args.unordered:
            parser.error("--unordered requires a trio without --path")
        try:
            from .network import run, run_copies, run_breakpoints
        except ModuleNotFoundError as exc:
            if (exc.name or "").partition(".")[0] != "genetic_network":
                raise
            parser.error(f"The {args.mode} command requires genetic-network-discovery. "
                         "Install genetic-kinship[network] to include it.")
    try:
        if args.mode == "breakpoints":
            if len(args.people) not in (3, 4) or len(set(args.people)) != len(args.people):
                raise ValueError("Supply three or four distinct people")
            data, meta = load(args.observations, args.people)
            run_breakpoints(args, data, meta)
            return
        if args.mode == "copies":
            if args.check_order and not args.parent_child:
                raise ValueError("--check-order requires --parent-child")
            if not 2 <= len(args.people) <= 4 or len(set(args.people)) != len(args.people):
                raise ValueError("Supply two to four distinct people")
            data, meta = load(args.observations, args.people)
            run_copies(args, data, meta)
            return
        ids = args.path or args.trio
        start = path_start(ids, args.trio)
        data, meta = load(args.observations, ids, allow_unmarked=args.mode == "network")
        run(args, data, meta, start)
    except (ValueError, KeyError, TypeError, OSError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
