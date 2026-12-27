#!/usr/bin/env python3
"""Scan aligned profiles, test historical extensions and follow measured links."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

from genetic_network.model import require
from genetic_network.pedigrees.validation import TIERS
from prescreen_global import write_tsv
from profile_inputs import Queries, fingerprint, fresh, prepare, read, record, unique_ids, verify
from profile_routes import routes
from profile_scores import ENTRY, SEED, Screen


def scan(args, reference, out):
    queries = Queries(args.queries, reference)
    selected = unique_ids(args.profile) if args.profile else list(queries.rows)
    require(set(selected) <= queries.rows.keys(), "Unknown scan profile")
    options = {}
    if args.protocol:
        from profile_snowball import TARGET, provenance, read_protocol
        protocol = read_protocol(args.protocol)
        options = provenance(protocol)
        with (out / "targets.tsv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(TARGET)
            screen = Screen(args.prepared, reference, queries, selected,
                            weak_z=protocol["weak_z"], save_target=writer.writerow)
            screen.run()
    else:
        screen = Screen(args.prepared, reference, queries, selected)
        screen.run()
    write_tsv(out / "starts.tsv", screen.starts, SEED)
    write_tsv(out / "entries.tsv", screen.entries, ENTRY)
    write_tsv(out / "assignments.tsv", screen.assignments,
              "profile seed first opposite conflicts_first conflicts_opposite assignment".split())
    summary = []
    for name in selected:
        q = queries.rows[name]
        hits = [r for r in screen.entries if r["profile"] == name]
        kept = [r for r in hits if r["kept"]]
        summary.append(dict(profile=name, subject=q["person"], kind=q["kind"],
                            called_markers=int((queries.calls[name] < 3).sum()),
                            starts=sum(r["profile"] == name for r in screen.starts),
                            entries=len(hits), kept=len(kept), people=len({r["person"] for r in kept}),
                            **{k: sum(r["mode"] == k for r in kept) for k in ("diploid", "template", "direct")}))
    write_tsv(out / "summary.tsv", summary, list(summary[0]))
    if args.panel:
        args.scan = out
        routes(args, reference, screen.entries, out / "routes")
    record(out, "scan", reference=fingerprint(reference), queries=queries.digests, profiles=selected, **options)


def parser():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="action", required=True)
    prep = sub.add_parser("prepare", help="Check and cache a packed historical bundle and reference grids")
    prep.add_argument("--bundle", type=Path, required=True)
    prep.add_argument("--reference", type=Path, required=True)
    prep.add_argument("--build", required=True)
    run = sub.add_parser("scan", help="Screen a directory of one or more prepared profiles")
    run.add_argument("--protocol", type=Path, help="Retain diploid targets for this backward extension protocol")
    extend = sub.add_parser("extend", help="Compare historical pairs once at markers outside the modern arrays")
    extend.add_argument("--strata", type=Path, help="Dated historical strata TSV (default: prepared panel.tsv)")
    exchange = sub.add_parser("exchange", help="Reassign intermediates within sites on the saved opportunities")
    exchange.add_argument("--extension", type=Path, required=True, help="Completed extend directory")
    exchange.add_argument("--test", choices=("scores", "full"), default="scores")
    exchange.add_argument("--draws", type=int, default=39)
    exchange.add_argument("--seed", type=int, default=1347)
    follow = sub.add_parser("routes", help="Revisit saved entries after a graph update")
    check = sub.add_parser("validate", help="Audit selected query pairs with one population fit")
    for cmd in (prep, run, follow, check, extend, exchange):
        cmd.add_argument("--out", type=Path, required=True, help="New private directory")
        if cmd != prep:
            cmd.add_argument("--prepared", type=Path, required=True)
    for cmd in (run, check):
        cmd.add_argument("--queries", type=Path, required=True)
        cmd.add_argument("--profile", action="append", help="Select a profile by ID (repeatable)")
    for cmd in (follow, check, extend):
        cmd.add_argument("--scan", type=Path, required=True)
    for cmd in (run, follow):
        graph = cmd.add_mutually_exclusive_group(required=cmd == follow)
        graph.add_argument("--panel", type=Path, help="Discovery JSONL panel")
        graph.add_argument("--collection", type=Path, help="Release with merged panel and pedigree records")
        cmd.add_argument("--evidence", type=Path, help="Panel-bound pedigree records")
        cmd.add_argument("--dates", type=Path, help="Reviewed calendar overrides")
        cmd.add_argument("--validation", type=Path, help="Pair validation policy and assessments")
        cmd.add_argument("--min-validation", choices=TIERS)
    check.add_argument("--pairs-tsv", type=Path, help="Selected profile and historical IDs (a, b)")
    check.add_argument("--cohort", type=Path, help="Alternate packed historical cohort for calibration")
    check.add_argument("--entry-windows", action="store_true", help="Audit the selected pairs' entry spans too")
    check.add_argument("--workers", type=int, default=1, help="Pair workers sharing one population fit")
    check.add_argument("--reuse", type=Path, help="Prior validation directory for the same fit inputs")
    check.add_argument("--global-screen", action="store_true", help="Also nominate genome-wide leads")
    check.add_argument("--count-backend", choices=("numpy", "cuda", "rocm"), default="numpy")
    check.add_argument("--gpu-memory-mib", type=int)
    check.add_argument("--basis-ids", type=Path)
    check.add_argument("--peer-min-snps", type=int, default=200000)
    check.add_argument("--peer-min-ratio", type=float, default=.94)
    check.add_argument("--peer-exclude-col", action="append", default=[])
    check.add_argument("--with-pedigree-model", action="store_true")
    check.add_argument("--with-genetic-kinship", action="store_true")
    check.add_argument("--loco", action="store_true")
    return cli


def main(argv=None):
    args = parser().parse_args(argv)
    if getattr(args, "collection", None):
        release = args.collection.resolve(strict=True)
        args.panel = release / "merged.jsonl"
        context = release / "context/merged"
        args.evidence = args.evidence or context / "pedigrees.jsonl"
        if args.min_validation:
            args.validation = args.validation or context / "validation.jsonl"
    with fresh(args.out) as out:
        if args.action == "prepare":
            prepare(args, out)
            return 0
        if args.action == "scan":
            require(args.panel or not any((args.evidence, args.dates, args.min_validation, args.validation)),
                    "Supply --panel for traversal options")
            scan(args, verify(args.prepared, "reference"), out)
            return 0
        subset = ["panel.tsv", "coordinates.npz"] if args.action == "routes" else None
        ref = verify(args.prepared, "reference", subset)
        if args.action in ("extend", "exchange"):
            from profile_snowball import extend, exchange
            if args.action == "extend":
                extend(args, ref, out)
            else:
                exchange(args, ref, out)
            return 0
        saved = verify(args.scan, "scan", ["entries.tsv"])
        require(saved["reference"] == fingerprint(ref), "Different prepared reference")
        entries = read(args.scan / "entries.tsv", " ".join(ENTRY))
        if args.action == "routes":
            routes(args, ref, entries, out)
        else:
            from profile_validation import validate
            queries = Queries(args.queries, ref)
            require(queries.digests == saved["queries"], "Different query inputs")
            args.profile = args.profile or saved["profiles"]
            require(set(args.profile) <= set(saved["profiles"]), "Profile outside the saved scan")
            validate(args, ref, queries, entries, out)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError, ImportError) as e:
        raise SystemExit(str(e))
