"""Direct lineage comparisons, grouped membership and optional pedigree review."""
from collections import defaultdict
from itertools import combinations, product

from ..chronology import calendar, date_intervals
from ..model import encode, require
from ..pedigrees.search import Layer
from ..reconsider import pair
from .evidence import Evidence, POSITIVE, SYSTEMS, blank_archive, check_pair, compare, digest
from .inheritance import assess
from .projection import project

COMPARISON = "a b system branch_a branch_b state shared same_label".split()
KEYS = ["left", "right"]
CALL = "person system id method tree version branch resolution support source_sha256".split()
OBSERVATION = CALL + ["flags", "markers", "origins", "key"]


def scope(panel, evidence, systems, start, trio, backward, blocked, bounds=None):
    require((start is None) != (trio is None), "Choose a starting person or a trio")
    if trio is not None:
        require(not backward and len(trio) == len(set(trio)) == 3
                and set(trio) <= evidence.people - panel.modern,
                "Expected three distinct eligible historical people")
        comparisons = list(combinations(trio, 2))
        require(not any(pair(a, b) in blocked for a, b in comparisons),
                "Masked comparison or identity hold in trio")
        return list(trio), comparisons
    require(start in evidence.people, "Unknown or reserved starting person")
    available = {s for s in systems if (start, s) in evidence.calls}
    require(available, "No starting observation in the selected system")
    candidates = {x for x, s in evidence.calls if s in available and x != start
                  and pair(start, x) not in blocked}
    if bounds is not None:
        require(start in panel.modern or start in bounds, "Unknown starting date")
        candidates = {x for x in candidates if x in bounds
                      and (start in panel.modern or bounds[x][0] <= bounds[start][1])}
    elif backward:
        candidates = {x for x in candidates if x in panel.years
                      and (start in panel.modern or panel.years[x] <= panel.years[start])}
    ordered = sorted(candidates)
    return [start, *ordered], [(start, x) for x in ordered]


def observation_rows(evidence, people, systems):
    for person, system in product(people, systems):
        for key in evidence.calls.get((person, system), ()):
            row = evidence.observations[key]
            yield dict(key=key, **{k: row[k] for k in CALL},
                       flags=encode(row["flags"]), markers=encode(row.get("markers")),
                       origins=encode(sorted(evidence.origins[key].values(), key=encode)))


def references(evidence):
    """Identify the reviewed trees, crosswalks and mappings without exporting out-of-scope people."""
    for row in [*sorted(evidence.tree_rows.values(), key=encode), *evidence.mappings]:
        yield dict(kind=row["kind"], system=row.get("system"), tree=row.get("tree"),
                   version=row.get("version"), network=row.get("network"),
                   source_release=row.get("source_release"), source=row["source"],
                   source_sha256=row["source_sha256"], record_sha256=digest(row))
    for row in sorted(evidence.crosswalk_rows.values(), key=encode):
        yield dict(kind=row["kind"], system=row["system"], tree=row["tree"],
                   version=row["version"], network=None, source_release=None,
                   source=row["source"], source_sha256=row["source_sha256"],
                   record_sha256=row["record_sha256"])


def person_rows(panel, layer, times, audit, people):
    for who in people:
        profile = panel.people.get(who, {})
        t = times.get(who)
        kind, source = audit.get(who, ("unknown", "participant"))
        birth = layer.births.get(who, {})
        yield dict(person=who, kind="participant" if who in panel.modern else "historical",
                   date=profile.get("date"), mean_ce=profile.get("mean_ce"),
                   review=profile.get("review"), sex=birth.get("sex", "?"),
                   earliest_birth=t.first if t else None, latest_birth=t.last if t else None,
                   calendar=kind, calendar_source=source)


def comparison(evidence, left, right, labels_only):
    orig_x, orig_y = evidence.observations[left], evidence.observations[right]
    x, y = orig_x, orig_y
    trees = evidence.trees
    if not labels_only and left in evidence.projected and right in evidence.projected:
        a, b = evidence.projected[left], evidence.projected[right]
        if (a["tree"], a["version"]) == (b["tree"], b["version"]):
            x, y, trees = a, b, evidence.projection_trees
    state, shared = compare(x, y, trees, labels_only)
    return dict(a=orig_x["person"], b=orig_y["person"], system=orig_x["system"], left=left, right=right,
                branch_a=orig_x["branch"], branch_b=orig_y["branch"],
                same_label=int(orig_x["branch"] is not None and orig_x["branch"] == orig_y["branch"]),
                state=state, shared=shared)


def conclusion(rows, review):
    """Do not choose a convenient replicate or let an uncertain call force a conflict."""
    if not rows:
        return "missing"
    if review:
        return "review"
    states = {row["state"] for row in rows}
    if states <= POSITIVE:
        return "label_only" if "same_label" in states else "compatible"
    if len(states) == 1:
        return next(iter(states))
    return "review"


def _effective(evidence, keys):
    """Keep resolved calls active when they coexist with an unflagged blank archive placeholder."""
    active = [k for k in keys if not blank_archive(evidence.observations[k])]
    return tuple(active) if active else keys


def comparisons(evidence, people, pairs, systems, labels_only, layer):
    review, replicates = set(), []
    for person, system in product(people, systems):
        keys = evidence.calls.get((person, system), ())
        if system == "Y" and layer.births.get(person, {}).get("sex") == "F" and keys:
            review.add((person, system))
        for left, right in combinations(keys, 2):
            result = comparison(evidence, left, right, labels_only)
            benign_blank = (blank_archive(evidence.observations[left])
                            != blank_archive(evidence.observations[right]))
            if result["state"] not in POSITIVE and not benign_blank:
                review.add((person, system))
            replicates.append(result)

    results, findings = [], {}
    for a, b in pairs:
        for system in systems:
            left = _effective(evidence, evidence.calls.get((a, system), ()))
            right = _effective(evidence, evidence.calls.get((b, system), ()))
            rows = [comparison(evidence, x, y, labels_only) for x, y in product(left, right)]
            finding = conclusion(rows, (a, system) in review or (b, system) in review)
            findings[a, b, system] = finding
            results.extend(dict(row, finding=finding) for row in rows)
    return results, findings, replicates


def grouped(evidence, results):
    """Only direct matches with the start enter a group. No candidate-candidate edges."""
    groups = defaultdict(set)
    for row in results:
        if row["finding"] not in ("compatible", "label_only"):
            continue
        anchor = evidence.projected.get(row["left"], evidence.observations[row["left"]])
        tree, version = ("", "") if row["state"] == "same_label" else (
            anchor["tree"], anchor["version"])
        groups[row["system"], tree, version, row["shared"]].add(row["b"])
    for (system, tree, version, branch), members in sorted(groups.items()):
        yield dict(system=system, tree=tree, version=version, shared=branch,
                   count=len(members), members=encode(sorted(members)))


def context(layer, pairs, blocked, eligible):
    """Keep measured segments, reviewed relationships and screened starts distinct."""
    wanted = {pair(a, b) for a, b in pairs}
    rows = {}

    def add(a, b, kind, data):
        record = dict(a=a, b=b, kind=kind, evidence=encode(data))
        rows[encode(record)] = record

    for a, b in wanted:
        for link in layer.links.get((a, b), ()):
            add(a, b, "link", dict(ref=link.ref, span=link.span.values(),
                                   network=layer.panel.link_sources.get(link)))
        if (a, b) in layer.evidence:
            add(a, b, "arm", layer.evidence[a, b])
    for entry in layer.panel.entries:
        keys = {pair(entry.a, entry.b), pair(entry.a, entry.origin), pair(entry.b, entry.origin)}
        if entry.origin not in eligible or keys & blocked:
            continue
        for a, b in keys & wanted:
            add(a, b, "entry", dict(seed=entry.seed, participants=[entry.a, entry.b],
                                    origin=entry.origin, span=entry.span.values()))
    return [rows[k] for k in sorted(rows)]


def report(panel, lineages, *, start=None, trio=None, system=None, backward=False, backward_by="mean",
           labels_only=False, sources=None, records=(), dates=(), hide=(), state=None, projection=None):
    """Return tables for one direct search or historical trio, without issuing work."""
    require(system is None or system in SYSTEMS, "Unknown lineage system")
    systems = (system,) if system else SYSTEMS
    evidence = Evidence(panel, lineages, sources)
    if projection is not None:
        projection_hash = project(panel, evidence, projection)
    records, dates = list(records), list(dates)
    layer = Layer(panel, records, state)
    hidden = {check_pair(evidence.people, a, b) for a, b in hide}
    blocked = hidden | evidence.holds | {k for k in layer.evidence if layer.held(k)}
    require(backward or backward_by == "mean", "Specify backward search for date ordering")
    bounds = None
    if backward_by != "mean":
        bounds = date_intervals(panel.people, layer.births, dates, panel.digest, backward_by)
    people, pairs = scope(panel, evidence, systems, start, trio, backward, blocked, bounds)
    times, audit = calendar(panel.people, layer.births, dates, panel.digest)
    observations = list(observation_rows(evidence, people, systems))
    results, findings, replicates = comparisons(evidence, people, pairs, systems, labels_only, layer)
    groups = list(grouped(evidence, results)) if start is not None else []
    matches = {b for (a, b, s), f in findings.items() if f in ("compatible", "label_only")}
    summary = dict(release=panel.digest, start=start, trio=encode(list(trio) if trio else None),
                   systems=encode(systems), matched_people=len(matches) if start is not None else None,
                   backward=int(backward), labels_only=int(labels_only), hidden=encode(sorted(hidden)),
                   observations=len(observations), compared=len(pairs), groups=len(groups),
                   observation_sha256=digest(observations), mappings_sha256=digest(evidence.mappings),
                   holds_sha256=digest(sorted(evidence.holds)),
                   trees_sha256=digest(sorted(evidence.tree_rows.values(), key=encode)),
                   evidence_sha256=digest(sorted(records, key=encode)),
                   dates_sha256=digest(sorted(dates, key=encode)))
    if bounds is not None:
        summary.update(backward_by=backward_by)
    tables = {
        "summary": ([summary], None),
        "people": (list(person_rows(panel, layer, times, audit, people)), None),
        "observations": (observations, OBSERVATION),
        "replicates": (replicates, COMPARISON + KEYS),
        "comparisons": (results, COMPARISON + ["finding"] + KEYS),
        "groups": (groups, "system tree version shared count members".split()),
        "context": (context(layer, pairs, blocked, evidence.people), "a b kind evidence".split()),
    }
    if projection is not None:
        summary["projection_sha256"] = projection_hash
        if evidence.crosswalked:
            projected = [
                dict(
                    key=r["key"], system=r["system"], branch=r["branch"],
                    projected_branch=evidence.projected[r["key"]]["branch"],
                    mapped_via="crosswalk" if r["key"] in evidence.crosswalked else "exact",
                    tree=evidence.projected[r["key"]]["tree"],
                    version=evidence.projected[r["key"]]["version"],
                )
                for r in observations if r["key"] in evidence.projected
            ]
            tables["projection"] = (
                projected, "key system branch projected_branch mapped_via tree version".split()
            )
        else:
            projected = [
                dict(
                    key=r["key"], system=r["system"], branch=r["branch"],
                    tree=evidence.projected[r["key"]]["tree"],
                    version=evidence.projected[r["key"]]["version"],
                )
                for r in observations if r["key"] in evidence.projected
            ]
            tables["projection"] = (projected, "key system branch tree version".split())
    if evidence.tree_rows or evidence.mappings or evidence.crosswalk_rows:
        tables["references"] = (list(references(evidence)), None)
    if trio is not None:
        models, paths = assess(trio, systems, layer, times, findings)
        summary.update(models=len(models), open_models=sum(r["status"] == "open" for r in models),
                       challenged_models=sum(r["status"] == "challenged" for r in models))
        tables["models"] = (models, None)
        tables["transmissions"] = (paths, None)
    if bounds is not None:
        for row in tables["people"][0]:
            row["order_early"], row["order_late"] = bounds.get(row["person"], (None, None))
    return tables
