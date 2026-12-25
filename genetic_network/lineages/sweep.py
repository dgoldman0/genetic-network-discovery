"""Read-only bulk all-vs-all Y and mitochondrial lineage sweeps via an inverted index."""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import combinations, product

from ..chronology import calendar
from ..model import encode, require
from ..pedigrees.search import Layer
from ..reconsider import pair
from .evidence import (
    Evidence,
    POSITIVE,
    SYSTEMS,
    blank_archive,
    check_pair,
    digest,
    tree_key,
)
from .projection import project
from .search import (
    _effective,
    comparison,
    conclusion,
    observation_rows,
    references,
)

MATCH_FIELDS = (
    "a b system relation state finding tree version shared branch_a branch_b "
    "methods gap_years networks_a networks_b linked relationship left right"
).split()
DUAL_FIELDS = (
    "a b exact_both "
    "y_relation y_state y_finding y_shared y_branch_a y_branch_b "
    "mt_relation mt_state mt_finding mt_shared mt_branch_a mt_branch_b "
    "gap_years networks_a networks_b linked relationship"
).split()
COUNT_FIELDS = "system relation finding tree version shared pairs".split()
NETWORK_COUNT_FIELDS = (
    "networks_1 networks_2 exact_Y nested_Y exact_mt nested_mt total_exact total_matches"
).split()

_STATE_RANK = {"same_branch": 0, "same_label": 1, "ancestor": 2, "descendant": 3}


def _networks(panel, evidence, multi):
    if not multi:
        return {}
    nets = {
        who: frozenset(panel.people[who].get("networks") or panel.people[who].get("source_networks") or ())
        for who in panel.people
    }
    for mapping in evidence.mappings:
        net = mapping["network"]
        for target in mapping["people"].values():
            if target in panel.modern:
                nets[target] = frozenset((net,))
    return nets


def _pair_same_bucket(members, firsts, lasts, max_gap, cross_panel, nets, blocked, out):
    if max_gap is not None:
        ordered = sorted(members, key=lambda p: (firsts[p], p))
        n = len(ordered)
        for i in range(n):
            a = ordered[i]
            na = nets.get(a)
            limit = lasts[a] + max_gap
            for j in range(i + 1, n):
                b = ordered[j]
                if firsts[b] > limit:
                    break
                if cross_panel and not na.isdisjoint(nets[b]):
                    continue
                pk = (a, b) if a < b else (b, a)
                if pk not in blocked:
                    out.add(pk)
    else:
        ordered = sorted(members)
        n = len(ordered)
        for i in range(n):
            a = ordered[i]
            na = nets.get(a)
            for j in range(i + 1, n):
                b = ordered[j]
                if cross_panel and not na.isdisjoint(nets[b]):
                    continue
                pk = (a, b)
                if pk not in blocked:
                    out.add(pk)


def _pair_two_buckets(desc, anc, firsts, lasts, max_gap, cross_panel, nets, blocked, out):
    if max_gap is not None:
        d_ord = sorted(desc, key=lambda p: (firsts[p], p))
        a_ord = sorted(anc, key=lambda p: (firsts[p], p))
        d_firsts = [firsts[p] for p in d_ord]
        a_firsts = [firsts[p] for p in a_ord]
        n_a, n_d = len(a_ord), len(d_ord)
        # Pass 1: firsts[u] <= firsts[v]
        for u in d_ord:
            nu = nets.get(u)
            limit = lasts[u] + max_gap
            j = bisect_left(a_firsts, firsts[u])
            while j < n_a and a_firsts[j] <= limit:
                v = a_ord[j]
                j += 1
                if u == v:
                    continue
                if cross_panel and not nu.isdisjoint(nets[v]):
                    continue
                pk = (u, v) if u < v else (v, u)
                if pk not in blocked:
                    out.add(pk)
        # Pass 2: firsts[v] < firsts[u]
        for v in a_ord:
            nv = nets.get(v)
            limit = lasts[v] + max_gap
            i = bisect_right(d_firsts, firsts[v])
            while i < n_d and d_firsts[i] <= limit:
                u = d_ord[i]
                i += 1
                if u == v:
                    continue
                if cross_panel and not nv.isdisjoint(nets[u]):
                    continue
                pk = (u, v) if u < v else (v, u)
                if pk not in blocked:
                    out.add(pk)
    else:
        for u in desc:
            nu = nets.get(u)
            for v in anc:
                if u == v:
                    continue
                if cross_panel and not nu.isdisjoint(nets[v]):
                    continue
                pk = (u, v) if u < v else (v, u)
                if pk not in blocked:
                    out.add(pk)


def _representative(evidence, rows):
    """Choose one deterministic representative comparison among compatible observation pairs."""
    def score(row):
        rank = _STATE_RANK[row["state"]]
        depth = 0
        if row["state"] != "same_label" and row["shared"] is not None:
            left_key = row["left"]
            if left_key in evidence.projected and row["right"] in evidence.projected:
                a, b = evidence.projected[left_key], evidence.projected[row["right"]]
                if (a["tree"], a["version"]) == (b["tree"], b["version"]):
                    tk = tree_key(a)
                    depth = len(evidence.projection_trees[tk].path(row["shared"]))
                else:
                    orig = evidence.observations[left_key]
                    tk = tree_key(orig)
                    depth = len(evidence.trees[tk].path(row["shared"])) if tk in evidence.trees else 0
            else:
                orig = evidence.observations[left_key]
                if orig["tree"]:
                    tk = tree_key(orig)
                    depth = len(evidence.trees[tk].path(row["shared"])) if tk in evidence.trees else 0
        return (rank, -depth, row["shared"] or "", row["left"], row["right"])

    return min(rows, key=score)


def _review_set(evidence, eligible_people, systems, labels_only, layer):
    review = set()
    for person in eligible_people:
        is_female = layer.births.get(person, {}).get("sex") == "F"
        for sys_k in systems:
            keys = evidence.calls.get((person, sys_k), ())
            if not keys:
                continue
            if sys_k == "Y" and is_female:
                review.add((person, sys_k))
                continue
            for left, right in combinations(keys, 2):
                result = comparison(evidence, left, right, labels_only)
                benign_blank = (
                    blank_archive(evidence.observations[left])
                    != blank_archive(evidence.observations[right])
                )
                if result["state"] not in POSITIVE and not benign_blank:
                    review.add((person, sys_k))
                    break
    return review


def _index_candidates(evidence, people_by_sys, effective_by_ps, sys_k, labels_only,
                      exact_only, firsts, lasts, max_gap, cross_panel, nets, blocked):
    """Build an inverted index guaranteeing a complete superset of compatible pairs."""
    proj_buckets = defaultdict(lambda: defaultdict(set))
    native_buckets = defaultdict(lambda: defaultdict(set))
    label_buckets = defaultdict(set)

    for person in people_by_sys:
        for key in effective_by_ps[person, sys_k]:
            orig = evidence.observations[key]
            if not orig["branch"] or orig["support"] == "uncertain" or orig["flags"]:
                continue
            if not labels_only and key in evidence.projected:
                proj = evidence.projected[key]
                tk = tree_key(proj)
                path = evidence.projection_trees[tk].path(proj["branch"])
                if path:
                    proj_buckets[tk][path[0]].add(person)
            if not labels_only and orig["tree"]:
                tk = tree_key(orig)
                if tk in evidence.trees:
                    path = evidence.trees[tk].path(orig["branch"])
                    if path:
                        native_buckets[tk][path[0]].add(person)
            label_buckets[orig["branch"]].add(person)

    candidates = set()
    for buckets, trees in ((proj_buckets, evidence.projection_trees), (native_buckets, evidence.trees)):
        for tk, node_map in buckets.items():
            tree = trees[tk]
            for node, members in node_map.items():
                if len(members) >= 2:
                    _pair_same_bucket(members, firsts, lasts, max_gap, cross_panel, nets, blocked, candidates)
                if not exact_only:
                    for anc in tree.path(node)[1:]:
                        anc_members = node_map.get(anc)
                        if anc_members:
                            _pair_two_buckets(
                                members, anc_members, firsts, lasts, max_gap,
                                cross_panel, nets, blocked, candidates,
                            )

    for members in label_buckets.values():
        if len(members) >= 2:
            _pair_same_bucket(members, firsts, lasts, max_gap, cross_panel, nets, blocked, candidates)

    return candidates


def sweep(panel, lineages, *, system=None, labels_only=False, sources=None, records=(),
          dates=(), hide=(), state=None, projection=None, max_gap=None,
          exact_only=False, cross_panel=False):
    """Enumerate all compatible lineage pairs across a panel or union without mutating inputs."""
    require(system is None or system in SYSTEMS, "Unknown lineage system")
    require(max_gap is None or (type(max_gap) is int and max_gap >= 0),
            "Expected a non-negative integer max_gap")
    require(type(exact_only) is bool and type(cross_panel) is bool,
            "Expected boolean sweep filters")
    systems = (system,) if system else SYSTEMS
    multi = any("networks" in p or "source_networks" in p for p in panel.people.values())
    require(not cross_panel or multi, "Cross-panel sweep requires a union or multi-panel registry")

    evidence = Evidence(panel, lineages, sources)
    projection_hash = project(panel, evidence, projection) if projection is not None else None
    records, dates = list(records), list(dates)
    layer = Layer(panel, records, state)
    hidden = {check_pair(evidence.people, a, b) for a, b in hide}
    blocked = hidden | evidence.holds | {k for k in layer.evidence if layer.held(k)}
    times, _ = calendar(panel.people, layer.births, dates, panel.digest)
    nets = _networks(panel, evidence, multi)
    net_json = {who: encode(sorted(nets.get(who, ()))) for who in evidence.people}

    eligible_people = sorted(evidence.people)
    observations = list(observation_rows(evidence, eligible_people, systems))
    review = _review_set(evidence, eligible_people, systems, labels_only, layer)

    firsts = {who: t.first for who, t in times.items() if t is not None}
    lasts = {who: t.last for who, t in times.items() if t is not None}

    effective_by_ps = {}
    people_with_calls = set()
    active_by_sys = {sys_k: [] for sys_k in systems}
    for person in eligible_people:
        for sys_k in systems:
            keys = evidence.calls.get((person, sys_k), ())
            if not keys:
                continue
            people_with_calls.add(person)
            if (person, sys_k) in review:
                continue
            if max_gap is not None and person not in firsts:
                continue
            if cross_panel and not nets.get(person):
                continue
            effective_by_ps[person, sys_k] = _effective(evidence, keys)
            active_by_sys[sys_k].append(person)

    match_rows = []
    by_sys_pair = {sys_k: {} for sys_k in systems}
    branch_counts = Counter()
    net_counts = defaultdict(Counter)

    for sys_k in systems:
        candidates = _index_candidates(
            evidence, active_by_sys[sys_k], effective_by_ps, sys_k, labels_only,
            exact_only, firsts, lasts, max_gap, cross_panel, nets, blocked,
        )
        for a, b in sorted(candidates):
            left = effective_by_ps[a, sys_k]
            right = effective_by_ps[b, sys_k]
            rows = [comparison(evidence, x, y, labels_only) for x, y in product(left, right)]
            finding = conclusion(rows, False)
            if finding not in ("compatible", "label_only"):
                continue
            relation = (
                "exact"
                if any(r["state"] in ("same_branch", "same_label") for r in rows)
                else "nested"
            )
            if exact_only and relation != "exact":
                continue
            ta, tb = times.get(a), times.get(b)
            gap = None if ta is None or tb is None else max(0, max(ta.first, tb.first) - min(ta.last, tb.last))
            if max_gap is not None and (gap is None or gap > max_gap):
                continue
            rep = _representative(evidence, rows)
            if rep["state"] == "same_label":
                tree_name, tree_version = "", ""
            else:
                anchor = evidence.projected.get(rep["left"], evidence.observations[rep["left"]])
                tree_name, tree_version = anchor["tree"], anchor["version"]
            methods = encode(sorted({evidence.observations[k]["method"] for k in (*left, *right)}))
            linked = int((a, b) in layer.links)
            rel_label = layer.evidence.get((a, b), {}).get("evidence", "")
            row = dict(
                a=a, b=b, system=sys_k, relation=relation, state=rep["state"], finding=finding,
                tree=tree_name, version=tree_version, shared=rep["shared"],
                branch_a=rep["branch_a"], branch_b=rep["branch_b"], methods=methods,
                gap_years="NA" if gap is None else gap,
                networks_a=net_json[a], networks_b=net_json[b],
                linked=linked, relationship=rel_label,
                left=rep["left"], right=rep["right"],
            )
            match_rows.append(row)
            by_sys_pair[sys_k][a, b] = row
            branch_counts[sys_k, relation, finding, tree_name, tree_version, rep["shared"]] += 1
            if multi:
                p1, p2 = sorted((net_json[a], net_json[b]))
                net_counts[p1, p2][f"{relation}_{sys_k}"] += 1

    match_rows.sort(key=lambda r: (r["system"], r["relation"], r["shared"], r["a"], r["b"]))

    dual_rows = []
    if set(systems) == set(SYSTEMS):
        for a, b in sorted(by_sys_pair["Y"].keys() & by_sys_pair["mt"].keys()):
            ry = by_sys_pair["Y"][a, b]
            rmt = by_sys_pair["mt"][a, b]
            dual_rows.append(dict(
                a=a, b=b,
                exact_both=int(ry["relation"] == "exact" and rmt["relation"] == "exact"),
                y_relation=ry["relation"], y_state=ry["state"], y_finding=ry["finding"],
                y_shared=ry["shared"], y_branch_a=ry["branch_a"], y_branch_b=ry["branch_b"],
                mt_relation=rmt["relation"], mt_state=rmt["state"], mt_finding=rmt["finding"],
                mt_shared=rmt["shared"], mt_branch_a=rmt["branch_a"], mt_branch_b=rmt["branch_b"],
                gap_years=ry["gap_years"],
                networks_a=ry["networks_a"], networks_b=ry["networks_b"],
                linked=ry["linked"], relationship=ry["relationship"],
            ))
        dual_rows.sort(key=lambda r: (-r["exact_both"], r["a"], r["b"]))

    count_rows = [
        dict(system=s, relation=rel, finding=find, tree=t, version=v, shared=sh, pairs=n)
        for (s, rel, find, t, v, sh), n in sorted(
            branch_counts.items(),
            key=lambda kv: (-kv[1], kv[0][0], kv[0][1], kv[0][2], kv[0][3], kv[0][4], kv[0][5]),
        )
    ]

    exact_total = sum(1 for r in match_rows if r["relation"] == "exact")
    nested_total = len(match_rows) - exact_total
    dual_exact = sum(r["exact_both"] for r in dual_rows)

    summary = dict(
        release=panel.digest,
        mode="sweep",
        systems=encode(systems),
        labels_only=int(labels_only),
        exact_only=int(exact_only),
        cross_panel=int(cross_panel),
        max_gap="NA" if max_gap is None else max_gap,
        hidden=encode(sorted(hidden)),
        people=len(people_with_calls),
        review_people=len(review),
        matches=len(match_rows),
        exact_matches=exact_total,
        nested_matches=nested_total,
        dual_matches=len(dual_rows),
        dual_exact_matches=dual_exact,
        observations=len(observations),
        observation_sha256=digest(observations),
        mappings_sha256=digest(evidence.mappings),
        holds_sha256=digest(sorted(evidence.holds)),
        trees_sha256=digest(sorted(evidence.tree_rows.values(), key=encode)),
        evidence_sha256=digest(sorted(records, key=encode)),
        dates_sha256=digest(sorted(dates, key=encode)),
    )
    if projection_hash is not None:
        summary["projection_sha256"] = projection_hash

    tables = {
        "summary": ([summary], None),
        "matches": (match_rows, MATCH_FIELDS),
        "dual": (dual_rows, DUAL_FIELDS),
        "counts": (count_rows, COUNT_FIELDS),
    }
    if multi:
        net_rows = []
        for (p1, p2), c in sorted(
            net_counts.items(),
            key=lambda kv: (
                -(kv[1]["exact_Y"] + kv[1]["exact_mt"]),
                -(kv[1]["exact_Y"] + kv[1]["nested_Y"] + kv[1]["exact_mt"] + kv[1]["nested_mt"]),
                kv[0],
            ),
        ):
            te = c["exact_Y"] + c["exact_mt"]
            tm = te + c["nested_Y"] + c["nested_mt"]
            net_rows.append(dict(
                networks_1=p1, networks_2=p2,
                exact_Y=c["exact_Y"], nested_Y=c["nested_Y"],
                exact_mt=c["exact_mt"], nested_mt=c["nested_mt"],
                total_exact=te, total_matches=tm,
            ))
        tables["network_counts"] = (net_rows, NETWORK_COUNT_FIELDS)
    if evidence.tree_rows or evidence.mappings or evidence.crosswalk_rows:
        tables["references"] = (list(references(evidence)), None)
    return tables
