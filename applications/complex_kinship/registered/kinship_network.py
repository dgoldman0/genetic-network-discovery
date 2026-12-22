"""Read a Discovery release, check its constraints and fit the supplied observations."""
from itertools import combinations

from genetic_network.model import Panel, decode, encode
from genetic_network.pedigrees.families import families
from genetic_network.pedigrees.search import Layer, report
from genetic_network.workflow import export

from . import fit_path, fit_trio
from .review import review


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
    tables = report(panel, trio=args.trio, records=records, hide=[args.trio[::2]])
    ids = args.path or args.trio
    if args.path:
        check_path(panel, records, ids, args.trio)
    if meta["release"] != panel.digest or meta["assays"] != [panel.people[x]["assay"] for x in ids]:
        raise ValueError("Observation release, people or assays do not match the panel")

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
