"""Read a Discovery release, check its constraints and fit the supplied observations."""
from itertools import combinations

from genetic_network.model import Panel, decode, encode
from genetic_network.pedigrees.families import families
from genetic_network.pedigrees.search import Layer, report
from genetic_network.workflow import export

from . import fit_path, fit_trio, fit_unordered_trio
from .inference import winners
from .review import review


def unordered(panel, records, ids, data, meta):
    """Review every pair. An unordered comparison has no masked endpoint."""
    layer = Layer(panel, records)
    a, b, c = sorted(ids)
    checks = {}
    for order in ((a, b, c), (b, a, c), (a, c, b)):
        _, models = layer.inspect(order)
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

    if args.unordered:
        export(unordered(panel, records, ids, data, meta), args.out)
        print("Unordered trio, review only")
        return
    tables = report(panel, trio=args.trio, records=records, hide=[args.trio[::2]])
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
