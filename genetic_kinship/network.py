"""Read a Discovery release, check its constraints and fit the supplied observations."""
import csv
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from genetic_network.model import Panel, decode, encode
from genetic_network.pedigrees.families import families
from genetic_network.pedigrees.search import Layer, report
from genetic_network.workflow import export

from . import fit_path, fit_trio, fit_unordered_trio
from .inference import winners
from .review import review


def screened_reference_counts(registry, profiles, dosages, *, roles, excluded=()):
    """Count independent outside profiles and return the roster decisions alongside the counts."""
    import numpy as np
    from genetic_network.identity import Registry
    from .reference import reference_counts

    if not isinstance(registry, Registry):
        raise ValueError("Supply a reviewed registry")
    selection = registry.screen(profiles, roles=roles, excluded=excluded)
    data = np.asarray(dosages)
    if data.ndim != 2 or len(data) != len(selection.profiles):
        raise ValueError("Expected one dosage row per profile")
    # Repeated appearances of one observation are harmless. Different
    # calls for the same registered assay require source review.
    keep = selection.indices
    if "repeat" in selection.reasons:
        first = {selection.profiles[i]: i for i in keep}
        for i, reason in enumerate(selection.reasons):
            if reason == "repeat" and not np.array_equal(data[i], data[first[selection.profiles[i]]]):
                raise ValueError("Conflicting observations for a repeated assay")
    if len(keep) != len(data):
        data = data[list(keep)]
    return reference_counts(data), selection


def _inventory(folder, panel, records):
    try:
        from genetic_network.loci import digest
    except ImportError as exc:
        raise ValueError("Upgrade Discovery to a version with the loci command") from exc
    with (Path(folder)/"summary.tsv").open(encoding="utf8", newline="") as f:
        summary, = csv.DictReader(f, delimiter="\t")
    if (summary["release"] != panel.digest or summary["build"] != panel.build
            or summary["evidence_sha256"] != digest(records)):
        raise ValueError("Use the same panel and pedigree evidence as the inventory")
    return summary


def _location(location, panel, records, ids):
    """Bind a selected exported interval to this panel, evidence and unordered group."""
    folder, key = location
    _inventory(folder, panel, records)
    from genetic_network.loci import locus_id
    from genetic_network.model import Span
    with (Path(folder)/"loci.tsv").open(encoding="utf8", newline="") as f:
        matches = [r for r in csv.DictReader(f, delimiter="\t") if r["locus"] == key]
    if len(matches) != 1:
        raise ValueError("Expected one matching locus")
    r = matches[0]
    span = Span.parse([int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"]),
                       r["start_cm"], r["end_cm"]])
    if (decode(r["people"]) != sorted(ids) or r["basis"] not in ("measured", "screen")
            or key != locus_id(panel, r["basis"], r["source"] or None, ids, span)):
        raise ValueError("Locus coordinates or people do not match the inventory")
    return span, dict(locus=key, basis=r["basis"], source=r["source"],
                      first_bp=span.start_bp, last_bp=span.end_bp)


def _junction(location, panel, records, ids):
    from genetic_network.model import Span, number
    try:
        from genetic_network.junctions import geometry, junction_id
    except ImportError as exc:
        raise ValueError("Junctions require Discovery 0.8.2 or newer") from exc
    folder, key = location
    summary = _inventory(folder, panel, records)
    with (Path(folder)/"junctions.tsv").open(encoding="utf8", newline="") as f:
        matches = [r for r in csv.DictReader(f, delimiter="\t") if r["junction"] == key]
    if len(matches) != 1:
        raise ValueError("Expected one matching junction")
    row = matches[0]
    people = [row[k] for k in ("focal", "left", "right")]
    if ids[:3] != people:
        raise ValueError("Supply the focal person, left partner and right partner in that order")
    hidden = {tuple(p) for p in decode(summary["hidden"])}
    if any(p in hidden for p in combinations(sorted(ids), 2)):
        raise ValueError("Hidden pair in junction review")

    def arm(name):
        span = Span.parse([int(row["chrom"]), int(row[name+"_start_bp"]), int(row[name+"_end_bp"]),
                           row[name+"_start_cm"], row[name+"_end_cm"]])
        return span, row[name+"_ref"]

    left, right = arm("left"), arm("right")
    a, b = left[0], right[0]
    gap = geometry(a, b)
    if (row["basis"] not in ("measured", "screen") or gap is None
            or number(row["gap_cm"]) != gap
            or row["geometry"] != ("gap" if gap > 0 else "overlap" if gap < 0 else "touch")
            or [int(row["first_bp"]), int(row["last_bp"])] != sorted([a.end_bp, b.start_bp])
            or gap > number(summary["max_gap_cm"]) or min(a.length, b.length) < panel.minimum
            or key != junction_id(panel, row["basis"], row["source"] or None, people, left, right)):
        raise ValueError("Junction coordinates or witnesses do not match the inventory")
    span = Span(a.chrom, a.start_bp, b.end_bp, a.start_cm, b.end_cm)
    return span, dict(junction=key, basis=row["basis"], source=row["source"],
                      left_ref=left[1], right_ref=right[1], left_end_cm=str(a.end_cm),
                      right_start_cm=str(b.start_cm), first_bp=a.start_bp, last_bp=b.end_bp)


def _local_input(args, meta):
    panel = Panel.read(args.panel)
    records = ([decode(line) for line in args.evidence.read_text(encoding="utf-8").splitlines()]
               if args.evidence else [])
    layer = Layer(panel, records)
    ids = args.people
    for a, b in combinations(ids, 2):
        if layer.held(layer.check(a, b)):
            raise ValueError("Identity hold in local comparison")
    if meta["release"] != panel.digest or meta["assays"] != [panel.people[x]["assay"] for x in ids]:
        raise ValueError("Observation release, people or assays do not match the panel")
    return panel, records, layer


def run_breakpoints(args, data, meta):
    from . import breakpoints, carriers
    panel, records, _ = _local_input(args, meta)
    bounds, origin = None, dict(basis="manual")
    if args.junction or args.locus:
        select = _junction if args.junction else _location
        span, origin = select(args.junction or args.locus, panel, records, args.people)
        window = (span.chrom, span.start_cm, span.end_cm)
        bounds = (span.start_bp, span.end_bp)
    else:
        c, lo, hi = args.window or args.core
        window = (int(c), float(lo), float(hi))
    mode = carriers if args.core or args.locus else breakpoints
    tables = mode.compare(data, window, bounds=bounds)
    summary = dict(meta, assays=encode(meta["assays"]), people=encode(args.people), build=panel.build,
                   evidence_sha256=sha256(encode(sorted(map(encode, records))).encode()).hexdigest(),
                   chrom=window[0], start_cm=str(window[1]), end_cm=str(window[2]),
                   analysis="assumed_core" if mode is carriers else "partner_change",
                   status="review_only", **origin)
    tables["summary"] = ([summary], None)
    export(tables, args.out)
    print(encode(summary))


def run_copies(args, data, meta):
    from .copies import compare
    panel, records, layer = _local_input(args, meta)
    ids = args.people
    if args.parent_child:
        record = layer.evidence.get(layer.check(*ids[:2]), {})
        if record.get("evidence") != "parent_child" or record.get("parent") != ids[0]:
            raise ValueError("Supply the recorded parent and child in that order")
    bounds, origin = None, dict(basis="manual")
    if args.locus:
        span, origin = _location(args.locus, panel, records, ids)
        windows = [(span.chrom, span.start_cm, span.end_cm)]
        bounds = (span.start_bp, span.end_bp)
    else:
        windows = [(int(c), float(lo), float(hi)) for c, lo, hi in args.window]
    tables = compare(data, windows, parent_child=args.parent_child, bounds=bounds, split_bp=args.split_bp)
    summary = dict(meta, assays=encode(meta["assays"]), people=encode(ids), build=panel.build,
                   evidence_sha256=sha256(encode(sorted(map(encode, records))).encode()).hexdigest(),
                   split_bp=args.split_bp,
                   status="review_only", parent_child=int(args.parent_child), **origin)
    if args.check_order:
        swapped = dict(data, calls=data["calls"][:, [0, 1, 3, 2]])
        other = compare(swapped, windows, parent_child=True, bounds=bounds, split_bp=args.split_bp)
        rows = []
        for table in ("checks", "flanks"):
            if table not in tables:
                continue
            for a, b in zip(tables[table][0], other[table][0], strict=True):
                if a["comparison"] == "parent_child":
                    x, y = a["difference"], b["difference"]
                    rows.append(dict(chrom=a["chrom"], start_cm=a["start_cm"], end_cm=a["end_cm"],
                                     markers=a["markers"], observed=a["observed"], omit=a.get("omit"),
                                     side=a.get("side"), original=x, swapped=y,
                                     reversed="NA" if x == "NA" else int(x*y < 0)))
        tables["order"] = (rows, None)
        summary["check_order"] = 1
    tables["summary"] = ([summary], None)
    export(tables, args.out)
    print(encode(summary))


def unordered(panel, records, ids, data, meta, *, dates=()):
    """Review every pair. An unordered comparison has no masked endpoint."""
    layer = Layer(panel, records)
    dates = list(dates)
    a, b, c = sorted(ids)
    checks = {}
    for order in ((a, b, c), (b, a, c), (a, c, b)):
        _, models = layer.inspect(order, dates=dates) if dates else layer.inspect(order)
        checks[order] = {r["model"]: r for r in models}
    families_by_name = {f.name: f for f in families()}
    rows, selection = fit_unordered_trio(data, ids)
    models = []
    for r in rows:
        if r["markers"] != "all":
            continue
        order = r["a"], r["b"], r["c"]
        check = dict(checks[order][r["template"]])
        # Layer.inspect checks the two arms. Here the third pair can also
        # have a recorded parent direction, even for a shared template.
        ac = layer.evidence.get(layer.check(order[0], order[2]), {})
        if ac.get("evidence") == "parent_child":
            edges = families_by_name[r["template"]].edges
            if not any((p, q) in edges and ac["parent"] in ("unknown", person)
                       for p, q, person in (("A", "C", order[0]), ("C", "A", order[2]))):
                check.update(roles=0, feasible=0)
        check.update({k: r[k] for k in ("model", "a", "b", "c", "template", "centered", "aliases")})
        models.append(check)
    allowed = {r["model"] for r in models if r["feasible"]}
    assessments = []
    for mode in ("all", "tv"):
        values = {r["model"]: r["log_ratio"] for r in rows
                  if r["markers"] == mode and r["log_ratio"] != "NA"}
        feasible = {k: v for k, v in values.items() if k in allowed}
        assessments.append(dict(markers=mode, best=encode(winners(values)),
                                best_feasible=encode(winners(feasible)),
                                decision="review_only"))
    summary = dict(release=panel.digest, query=encode(sorted(ids)), unordered=1,
                   observations_sha256=meta["observations_sha256"], marker_stage=meta["marker_stage"],
                   **selection, models=len(models), feasible=len(allowed), joint_status="review_only")
    if dates:
        summary["dates_sha256"] = sha256(encode(dates).encode()).hexdigest()
    return dict(summary=([summary], None), models=(models, None), scores=(rows, None),
                assessment=(assessments, None))


def check_path(panel, records, ids, trio):
    """An endpoint mask hides labels but never clears identity holds."""
    layer = Layer(panel, records, hide=[trio[::2]])
    for a, b in combinations(ids, 2):
        if layer.held(layer.check(a, b)):
            raise ValueError("Identity hold on path")
    for a, b in zip(ids, ids[1:]):
        if layer.evidence.get(layer.check(a, b), {}).get("evidence") != "parent_child":
            raise ValueError(f"Expected a reviewed parent_child link between {a} and {b}")


def run(args, data, meta, start):
    panel = Panel.read(args.panel)
    records = []
    if args.evidence:
        records = [decode(line) for line in args.evidence.read_text(encoding="utf-8").splitlines()]
    ids = args.path or args.trio
    if args.path:
        check_path(panel, records, ids, args.trio)
    if meta["release"] != panel.digest or meta["assays"] != [panel.people[x]["assay"] for x in ids]:
        raise ValueError("Observation release, people or assays do not match the panel")

    options = {}
    if getattr(args, "dates", None):
        from genetic_network.chronology import read_dates
        dates = read_dates(args.dates)
        if not dates:
            raise ValueError("Empty calendar file")
        options["dates"] = dates
    if args.unordered:
        export(unordered(panel, records, ids, data, meta, **options), args.out)
        print("Unordered trio, review only")
        return
    tables = report(panel, trio=args.trio, records=records, hide=[args.trio[::2]], **options)
    trio = dict(data, calls=data["calls"][:, start:start+3])
    rows, selection = fit_trio(trio, families())
    summary = tables["summary"][0][0]
    if args.path:
        tables.update(fit_path(data, start))
        summary.update(path=encode(ids), path_status="review_only",
                       path_model="simple_parent_child", path_directions="hidden")
    checks = list(review(rows, tables["models"][0]))
    summary.update(observations_sha256=meta["observations_sha256"], marker_stage=meta["marker_stage"],
                   **selection, joint_status=checks[-1]["status"])
    tables["scores"] = (rows, None)
    tables["assessment"] = (checks, None)
    export(tables, args.out)
    print(checks[-1]["status"], "review only")
