#!/usr/bin/env python3
"""Declarative cohort selector for packed genotype bundles and schema: 1 networks.

Selects reproducible, provenance-pinned cohorts from either a packed Adaptive Kinship
genotype bundle (`bundle`), a schema: 1 Genetic Network Discovery panel or merged
registry release (`graph`), or both synchronized on the exact same individual set
(`both`), driven by a single declarative JSON specification (`cohort_schema: 1`).

Supported selection primitives (composable across ordered roles such as `focal`,
`anchor`, and `background`, plus global `exclude` and optional `--complement`):
  - Metadata and graph-topology filters (`panels_any`/`panels_all`/`panels_none`,
    `columns_in`, `columns_not_in`, numeric `ranges`, `date_overlap`,
    `roots_only`, `linked_only`, `singletons_only`, `family_singletons_only`,
    recursive `not`, explicit `ids` / `ids_file`). When a graph (`--panel` or
    `--registry`) is loaded, connected-component attributes (`link_degree`,
    `link_component_id`, `link_component_size`, `family_degree`,
    `family_component_id`, `family_component_size`) are exposed automatically
    for filtering and 1-per-family quotient caps.
  - Ancestry-space neighborhoods (`neighbors`) over a `prescreen_global.py`
    `embedding.npz` (`mean`, `per_seed`, `centroid`, or `min` distance modes,
    optional `min_ratio` / `mutual_min_ratio` and held-pair exclusion),
    graph-space neighborhoods (`graph_neighbors`: full connected-component
    closure or bounded k-hop expansion over `links` or `family` edges), and
    dynamic metadata-partition matching (`same_as` / `different_from` on
    scalar columns, multi-column tuples, or multi-token columns such as
    `site`, `country`, `map_id`, `panels`, or `family_component_id`).
  - Cohort complements (`--complement` / top-level `complement: true`, plus
    `exclude.cohorts` and `exclude.specs` to subtract saved cohorts or specs).
  - Deterministic group caps (`cap`: e.g., max profiles per site or family
    component, ranked by coverage, neighbor distance, lexical ID, or fixed seed).

Outputs:
  - `bundle`: standard 3-file Adaptive Kinship bundle (`panel.tsv` with
    `cohort_role`, byte-identical `markers.snp`, subsetted 2-bit `panel.npz`).
  - `graph`: standalone valid schema: 1 `panel.jsonl` (preserving per-link
    `network` tags for cross-map guards while recording original panel names in
    `source_networks`), plus filtered and digest-rebound `pedigrees.jsonl`,
    materialized standalone `lineages.jsonl`, and pruned `projection.jsonl` so
    all read-only `genetic_network` commands run directly on the cohort.
  - `both`: synchronized genotype bundle and graph files in one cohort directory.
  - Always writes canonical `cohort_spec.json`, `cohort_members.tsv`, and
    `cohort_manifest.tsv`.

Requires Python 3.10+ standard library for `graph` mode without `--embedding`,
and adds only NumPy when reading `panel.npz` or `embedding.npz`.
"""
from __future__ import annotations

import argparse
from collections import defaultdict, deque
import json
from pathlib import Path
import random

from .cohort_inputs import (
    MISSING_TOKENS, MULTI_TOKEN_COLS, _load_cohort_ids, _load_extra_metadata, _load_id_list,
    _load_membership, _load_pair_file, _normalize_partition_rules, _parse_float,
    _partition_rule_cols, _read_tsv, _req_label, _resolve_rel, _spec_graph_requirement, _split_tokens,
    _write_tsv, decode_strict, digest_obj, encode_canonical, file_sha256, load_bundle_dir,
    load_embedding_npz, load_panel_jsonl, load_pedigrees_jsonl, load_spec, validate_spec,
)
from .cohort_outputs import write_bundle_outputs, write_graph_outputs


def _compute_components(nodes: list[str], adj: dict[str, set[str]]) -> tuple[dict[str, str], dict[str, int]]:
    comp_id: dict[str, str] = {}
    comp_size: dict[str, int] = {}
    visited: set[str] = set()
    for start in nodes:
        if start in visited:
            continue
        members: list[str] = []
        q = deque([start])
        visited.add(start)
        while q:
            u = q.popleft()
            members.append(u)
            for v in adj.get(u, ()):
                if v not in visited:
                    visited.add(v)
                    q.append(v)
        cid = min(members)
        sz = len(members)
        for m in members:
            comp_id[m] = cid
            comp_size[m] = sz
    return comp_id, comp_size


def build_graph_topology(
    graph: dict | None,
    pedigrees_records: list[dict] | None,
    holds: set[tuple[str, str]],
) -> dict | None:
    """Compute measured-link and family (links + recorded/parent_child) adjacency & components."""
    if graph is None:
        return None
    people_by_id = graph["people_by_id"]
    nodes = sorted(people_by_id)
    reserved = {pid for pid, p in people_by_id.items() if p.get("reserved", False)}
    link_adj: dict[str, set[str]] = {pid: set() for pid in nodes}
    family_adj: dict[str, set[str]] = {pid: set() for pid in nodes}

    for lk in graph["links"]:
        a, b = lk["a"], lk["b"]
        if a not in people_by_id or b not in people_by_id or a in reserved or b in reserved:
            continue
        pk = (a, b) if a < b else (b, a)
        if pk in holds:
            continue
        link_adj[a].add(b)
        link_adj[b].add(a)
        family_adj[a].add(b)
        family_adj[b].add(a)

    if pedigrees_records:
        for r in pedigrees_records:
            if r.get("kind") == "arm" and r.get("evidence") in ("recorded", "parent_child"):
                a, b = r["a"], r["b"]
                if a not in people_by_id or b not in people_by_id or a in reserved or b in reserved:
                    continue
                pk = (a, b) if a < b else (b, a)
                if pk in holds:
                    continue
                family_adj[a].add(b)
                family_adj[b].add(a)

    link_cid, link_csz = _compute_components(nodes, link_adj)
    fam_cid, fam_csz = _compute_components(nodes, family_adj)
    return dict(
        link_adj=link_adj,
        family_adj=family_adj,
        link_cid=link_cid,
        link_csz=link_csz,
        fam_cid=fam_cid,
        fam_csz=fam_csz,
    )


def build_universe(
    *,
    mode: str = "both",
    bundle: dict | None,
    graph: dict | None,
    sync: str,
    membership: dict[str, set[str]] | None,
    membership_maps: dict[str, str] | None = None,
    extra_meta: dict[str, dict[str, str]] | None,
    births: dict[str, tuple[int, int]] | None,
    embedding: dict | None,
    graph_topo: dict | None = None,
) -> tuple[list[str], dict[str, dict], dict[str, set[str]]]:
    """Assemble unified per-ID attribute table for filtering and provenance."""
    if mode == "bundle":
        if bundle is None:
            raise ValueError("bundle mode requires a packed bundle")
        ids = list(bundle["gids"])
    elif mode == "graph":
        if graph is None:
            raise ValueError("graph mode requires a panel or registry")
        ids = [p["id"] for p in graph["people"]]
    elif bundle is not None and graph is not None:
        b_order = list(bundle["gids"])
        b_set = set(b_order)
        g_order = [p["id"] for p in graph["people"]]
        g_set = set(g_order)
        if sync == "intersection":
            ids = [x for x in b_order if x in g_set]
        else:
            ids = list(b_order) + [x for x in g_order if x not in b_set]
    elif bundle is not None:
        ids = list(bundle["gids"])
    elif graph is not None:
        ids = [p["id"] for p in graph["people"]]
    else:
        raise ValueError("Supply at least one of bundle or graph")

    attrs: dict[str, dict] = {}
    panels_by_id: dict[str, set[str]] = {}
    linked_ids = graph["linked_ids"] if graph is not None else set()

    for pid in ids:
        rec: dict[str, object] = {"id": pid, "genetic_id": pid}
        p_set: set[str] = set()

        if extra_meta and pid in extra_meta:
            for k, v in extra_meta[pid].items():
                if k not in ("id", "genetic_id") and v != "":
                    rec[k] = v

        if graph is not None and pid in graph["people_by_id"]:
            gp = graph["people_by_id"][pid]
            for k, v in gp.items():
                if k == "kind":
                    continue
                if k == "networks":
                    p_set.update(_split_tokens(v))
                elif k == "source_networks":
                    p_set.update(_split_tokens(v))
                    rec[k] = v
                else:
                    rec[k] = v
            rec["_root"] = bool(gp.get("root", False))
            rec["_reserved"] = bool(gp.get("reserved", False))
            rec["_linked"] = pid in linked_ids
            if graph_topo is not None and pid in graph_topo["link_cid"]:
                rec["link_degree"] = len(graph_topo["link_adj"][pid])
                rec["link_component_id"] = graph_topo["link_cid"][pid]
                rec["link_component_size"] = graph_topo["link_csz"][pid]
                rec["family_degree"] = len(graph_topo["family_adj"][pid])
                rec["family_component_id"] = graph_topo["fam_cid"][pid]
                rec["family_component_size"] = graph_topo["fam_csz"][pid]
        else:
            rec["_root"] = False
            rec["_reserved"] = False
            rec["_linked"] = False

        if bundle is not None and pid in bundle["row_by_id"]:
            _, br = bundle["row_by_id"][pid]
            for k, v in br.items():
                if v != "" or k not in rec:
                    rec[k] = v
            for col in ("panels", "networks", "source_networks", "source_bundle"):
                if col in br and br[col]:
                    p_set.update(_split_tokens(br[col]))

        if membership and pid in membership:
            p_set.update(membership[pid])

        if graph is not None and pid in graph["people_by_id"]:
            gp = graph["people_by_id"][pid]
            header_maps = graph["header"].get("maps")
            panel_maps: list[str] = []
            if isinstance(header_maps, dict):
                panel_maps = sorted({
                    str(header_maps[p]).strip()
                    for p in p_set
                    if p in header_maps and str(header_maps[p]).strip()
                })
            if panel_maps and "map_ids" not in rec:
                rec["map_ids"] = panel_maps
            if "map_id" not in rec or str(rec.get("map_id", "")).strip() == "":
                active_m = graph.get("active_maps_by_id", {}).get(pid, set())
                mem_m = membership_maps.get(pid, "") if membership_maps else ""
                if len(active_m) == 1:
                    rec["map_id"] = next(iter(active_m))
                elif mem_m and "," not in mem_m:
                    rec["map_id"] = mem_m
                elif len(panel_maps) == 1:
                    rec["map_id"] = panel_maps[0]
                elif isinstance(header_maps, dict):
                    root_maps = sorted({
                        str(header_maps[p]).strip()
                        for p in _split_tokens(gp.get("root_in"))
                        if p in header_maps and str(header_maps[p]).strip()
                    })
                    if len(root_maps) == 1:
                        rec["map_id"] = root_maps[0]

        if births and pid in births:
            rec.setdefault("_birth_early", births[pid][0])
            rec.setdefault("_birth_late", births[pid][1])

        if embedding is not None and embedding["n_called"] is not None and pid in embedding["idx_by_id"]:
            rec.setdefault("n_called", int(embedding["n_called"][embedding["idx_by_id"][pid]]))

        if p_set:
            rec["panels"] = ",".join(sorted(p_set))
        attrs[pid] = rec
        panels_by_id[pid] = p_set

    return ids, attrs, panels_by_id


# Input metadata columns have string keys and cannot override the selected calendar.
_CALENDAR_INTERVAL = object()


def _row_date_interval(rec: dict) -> tuple[float, float] | None:
    if _CALENDAR_INTERVAL in rec:
        return rec[_CALENDAR_INTERVAL]
    for lo_k, hi_k in (
        ("early_ce", "late_ce"),
        ("date_early", "date_late"),
        ("birth_early", "birth_late"),
        ("_birth_early", "_birth_late"),
    ):
        lo, hi = _parse_float(rec.get(lo_k)), _parse_float(rec.get(hi_k))
        if lo is not None and hi is not None:
            return (min(lo, hi), max(lo, hi))
    mean_v = _parse_float(rec.get("mean_ce"))
    if mean_v is not None:
        return (mean_v, mean_v)
    return None


def _compile_where(where: dict | None, base_dir: Path | None) -> dict:
    if not where:
        return {}
    compiled = dict(where)
    compiled["_id_set"] = _resolve_where_ids(where, base_dir)
    if where.get("not"):
        compiled["_not"] = _compile_where(where["not"], base_dir)
    return compiled


def _matches_where(
    pid: str,
    rec: dict,
    p_set: set[str],
    where: dict,
) -> bool:
    if not where:
        return True
    id_set = where.get("_id_set")
    if id_set is not None and pid not in id_set:
        return False
    if "panels_any" in where and p_set.isdisjoint(where["panels_any"]):
        return False
    if "panels_all" in where and not set(where["panels_all"]) <= p_set:
        return False
    if "panels_none" in where and not p_set.isdisjoint(where["panels_none"]):
        return False
    if "columns_in" in where:
        for col, vals in where["columns_in"].items():
            allowed = {str(v).strip() for v in vals}
            cur = str(rec.get(col, "")).strip()
            if cur not in allowed:
                return False
    if "columns_not_in" in where:
        for col, vals in where["columns_not_in"].items():
            banned = {str(v).strip() for v in vals}
            cur = str(rec.get(col, "")).strip()
            if cur in banned:
                return False
    if "ranges" in where:
        allow_missing = set(where.get("allow_missing_ranges", ()))
        for col, (lo, hi) in where["ranges"].items():
            v = _parse_float(rec.get(col))
            if v is None:
                if col in allow_missing:
                    continue
                return False
            if lo is not None and v < float(lo):
                return False
            if hi is not None and v > float(hi):
                return False
    if "date_overlap" in where and where["date_overlap"] is not None:
        lo_q, hi_q = where["date_overlap"]
        iv = _row_date_interval(rec)
        if iv is None:
            return False
        if lo_q is not None and iv[1] < float(lo_q):
            return False
        if hi_q is not None and iv[0] > float(hi_q):
            return False
    if where.get("roots_only") and not rec.get("_root"):
        return False
    if where.get("linked_only") and not rec.get("_linked"):
        return False
    if where.get("singletons_only") and rec.get("link_component_size") != 1:
        return False
    if where.get("family_singletons_only") and rec.get("family_component_size") != 1:
        return False
    if "_not" in where and _matches_where(pid, rec, p_set, where["_not"]):
        return False
    return True


def _resolve_where_ids(where: dict, base_dir: Path | None) -> set[str] | None:
    has_ids = "ids" in where
    has_file = bool(where.get("ids_file"))
    if not has_ids and not has_file:
        return None
    out: set[str] = set()
    if has_ids:
        out.update(s.strip() for s in where["ids"])
    if has_file:
        out.update(_load_id_list(_resolve_rel(where["ids_file"], base_dir)))
    return out


def _select_neighbors(
    candidates: list[str],
    nb_spec: dict,
    *,
    role_members: dict[str, list[str]],
    selected_order: list[str],
    embedding: dict | None,
    holds: set[tuple[str, str]],
    base_dir: Path | None,
) -> tuple[list[str], dict[str, float]]:
    import numpy as np

    if embedding is None:
        raise ValueError("Role uses 'neighbors' selector but --embedding was not supplied")

    seeds_spec = nb_spec["seeds"]
    if seeds_spec == "selected":
        seed_ids = list(selected_order)
    elif isinstance(seeds_spec, str) and seeds_spec.startswith("role:"):
        seed_ids = list(role_members[seeds_spec[5:]])
    else:
        seed_ids = [s.strip() for s in seeds_spec]

    if not seed_ids:
        raise ValueError(f"Neighbor selector resolved zero seed IDs for seeds={seeds_spec!r}")

    idx_by_id = embedding["idx_by_id"]
    missing_seeds = [s for s in seed_ids if s not in idx_by_id]
    if missing_seeds:
        raise ValueError(f"Seed ID(s) not present in embedding.npz: {missing_seeds[:5]}")

    seed_set = set(seed_ids)
    exclude_pairs: set[tuple[str, str]] = set()
    if nb_spec.get("exclude_held", True):
        exclude_pairs.update(holds)
    if nb_spec.get("exclude_pairs_file"):
        exclude_pairs.update(_load_pair_file(_resolve_rel(nb_spec["exclude_pairs_file"], base_dir)))

    r_all = embedding["r_all"]
    min_ratio = _parse_float(nb_spec.get("min_ratio"))
    mutual_min_ratio = _parse_float(nb_spec.get("mutual_min_ratio"))
    if (min_ratio is not None or mutual_min_ratio is not None) and r_all is None:
        raise ValueError(
            "neighbors.min_ratio / mutual_min_ratio requires 'r_all' in embedding.npz "
            "(re-run prescreen_global.py with --save-ratio-matrix)"
        )

    seed_idx = np.asarray([idx_by_id[s] for s in seed_ids], dtype=np.int64)
    emb = embedding["embedding"]
    seed_vecs = emb[seed_idx]  # (S, D)

    # Filter candidates present in embedding, non-seed, not held/excluded vs seeds, and >= min_ratio
    valid_cands: list[str] = []
    valid_cidx: list[int] = []
    for cid in candidates:
        if cid in seed_set or cid not in idx_by_id:
            continue
        if any(((cid, s) if cid < s else (s, cid)) in exclude_pairs for s in seed_ids):
            continue
        ci = idx_by_id[cid]
        if min_ratio is not None and r_all is not None:
            if float(np.min(r_all[ci, seed_idx])) < min_ratio:
                continue
        valid_cands.append(cid)
        valid_cidx.append(ci)

    if not valid_cands:
        return [], {}

    cidx_arr = np.asarray(valid_cidx, dtype=np.int64)
    c_vecs = emb[cidx_arr]  # (C, D)
    mode = nb_spec.get("mode", "mean")
    k = nb_spec.get("k")
    max_dist = _parse_float(nb_spec.get("max_distance"))

    def _greedy_pick(ranked: list[tuple[float, str, int]], limit_k: int | None) -> list[tuple[float, str]]:
        picked: list[tuple[float, str]] = []
        picked_idx: list[int] = []
        for dist_val, cid, ci in ranked:
            if max_dist is not None and dist_val > max_dist:
                break
            if mutual_min_ratio is not None and r_all is not None and picked_idx:
                if float(np.min(r_all[ci, picked_idx])) < mutual_min_ratio:
                    continue
            picked.append((dist_val, cid))
            picked_idx.append(ci)
            if limit_k is not None and len(picked) >= limit_k:
                break
        return picked

    if mode == "centroid":
        centroid = seed_vecs.mean(axis=0, keepdims=True)
        dists = np.linalg.norm(c_vecs - centroid, axis=1)
        ranked = sorted(zip(dists.tolist(), valid_cands, valid_cidx), key=lambda x: (x[0], x[1]))
        chosen = _greedy_pick(ranked, k)
        return [cid for _, cid in chosen], {cid: d for d, cid in chosen}

    # Pairwise distances (C, S)
    diff = c_vecs[:, None, :] - seed_vecs[None, :, :]
    dmat = np.linalg.norm(diff, axis=2)

    if mode == "mean":
        dists = dmat.mean(axis=1)
        ranked = sorted(zip(dists.tolist(), valid_cands, valid_cidx), key=lambda x: (x[0], x[1]))
        chosen = _greedy_pick(ranked, k)
        return [cid for _, cid in chosen], {cid: d for d, cid in chosen}

    if mode == "min":
        dists = dmat.min(axis=1)
        ranked = sorted(zip(dists.tolist(), valid_cands, valid_cidx), key=lambda x: (x[0], x[1]))
        chosen = _greedy_pick(ranked, k)
        return [cid for _, cid in chosen], {cid: d for d, cid in chosen}

    # mode == "per_seed"
    best_dist: dict[str, float] = {}
    ordered_chosen: list[str] = []
    seen_chosen: set[str] = set()
    for si in range(len(seed_ids)):
        col_d = dmat[:, si]
        ranked = sorted(zip(col_d.tolist(), valid_cands, valid_cidx), key=lambda x: (x[0], x[1]))
        chosen = _greedy_pick(ranked, k)
        for d_val, cid in chosen:
            if cid not in best_dist or d_val < best_dist[cid]:
                best_dist[cid] = d_val
            if cid not in seen_chosen:
                seen_chosen.add(cid)
                ordered_chosen.append(cid)
    ordered_chosen.sort(key=lambda cid: (best_dist[cid], cid))
    return ordered_chosen, best_dist


def _rank_candidates(
    candidates: list[str],
    attrs: dict[str, dict],
    *,
    order_by: str | None,
    descending: bool | None,
    seed: int,
    nb_dists: dict[str, float],
) -> list[str]:
    if order_by == "random":
        rng = random.Random(seed)
        tagged = [(rng.random(), cid) for cid in sorted(candidates)]
        tagged.sort()
        return [cid for _, cid in tagged]
    if order_by is not None:
        desc = True if descending is None else descending

        def _key(cid: str):
            v = _parse_float(attrs[cid].get(order_by))
            if v is None:
                return (1, 0.0, cid)
            return (0, -v if desc else v, cid)

        return sorted(candidates, key=_key)
    if nb_dists:
        return sorted(candidates, key=lambda cid: (nb_dists.get(cid, float("inf")), cid))
    return sorted(candidates)


def _apply_cap(
    candidates: list[str],
    cap_spec: dict,
    attrs: dict[str, dict],
    nb_dists: dict[str, float],
) -> tuple[list[str], dict[str, str], int]:
    gcol = cap_spec["group_col"]
    max_pg = cap_spec["max_per_group"]
    order_by = cap_spec.get("order_by")
    descending = cap_spec.get("descending")
    seed = cap_spec.get("seed", 2026)
    uncapped_missing = cap_spec.get("uncapped_if_missing", True)

    grouped: dict[str, list[str]] = defaultdict(list)
    uncapped: list[str] = []
    group_labels: dict[str, str] = {}
    for cid in candidates:
        raw = str(attrs[cid].get(gcol, "")).strip()
        if not raw or raw.lower() in MISSING_TOKENS:
            if uncapped_missing:
                uncapped.append(cid)
                group_labels[cid] = ""
            else:
                grouped["__missing__"].append(cid)
                group_labels[cid] = "__missing__"
        else:
            grouped[raw].append(cid)
            group_labels[cid] = raw

    kept: list[str] = list(uncapped)
    dropped = 0
    for grp in sorted(grouped):
        ranked = _rank_candidates(
            grouped[grp], attrs, order_by=order_by, descending=descending, seed=seed, nb_dists=nb_dists
        )
        kept.extend(ranked[:max_pg])
        dropped += max(0, len(ranked) - max_pg)

    # Preserve deterministic order across kept items
    kept_set = set(kept)
    ordered = [cid for cid in candidates if cid in kept_set]
    return ordered, group_labels, dropped


def _select_graph_neighbors(
    candidates: list[str],
    gn_spec: dict,
    *,
    role_members: dict[str, list[str]],
    selected_order: list[str],
    graph_topo: dict | None,
    holds: set[tuple[str, str]],
    excluded: set[str],
) -> tuple[list[str], dict[str, float]]:
    if graph_topo is None:
        raise ValueError("Role uses 'graph_neighbors' selector, which requires a graph (--panel or --registry)")

    seeds_spec = gn_spec["seeds"]
    if seeds_spec == "selected":
        seed_ids = list(selected_order)
    elif isinstance(seeds_spec, str) and seeds_spec.startswith("role:"):
        seed_ids = list(role_members[seeds_spec[5:]])
    else:
        seed_ids = [s.strip() for s in seeds_spec]

    if not seed_ids:
        raise ValueError(f"graph_neighbors resolved zero seed IDs for seeds={seeds_spec!r}")

    edges_mode = gn_spec.get("edges", "links")
    adj = graph_topo["link_adj"] if edges_mode == "links" else graph_topo["family_adj"]
    missing_seeds = [s for s in seed_ids if s not in adj]
    if missing_seeds:
        raise ValueError(f"graph_neighbors seed ID(s) not present in graph: {missing_seeds[:5]}")

    max_hops = gn_spec.get("hops")
    exclude_held = gn_spec.get("exclude_held", True)
    cand_set = set(candidates)

    dist: dict[str, int] = {}
    q: deque[str] = deque()
    for s in seed_ids:
        if s not in dist:
            dist[s] = 0
            q.append(s)

    while q:
        u = q.popleft()
        d = dist[u]
        if max_hops is not None and d >= max_hops:
            continue
        for v in sorted(adj.get(u, ())):
            if v in dist or v in excluded:
                continue
            if exclude_held and (((u, v) if u < v else (v, u)) in holds):
                continue
            dist[v] = d + 1
            q.append(v)

    chosen: list[tuple[int, str]] = []
    for cid, h in dist.items():
        if cid not in cand_set:
            continue
        if exclude_held and any(((cid, s) if cid < s else (s, cid)) in holds for s in seed_ids):
            continue
        chosen.append((h, cid))

    chosen.sort(key=lambda x: (x[0], x[1]))
    return [cid for _, cid in chosen], {cid: float(h) for h, cid in chosen}


def _resolve_seed_list(
    seeds_spec: object,
    role_members: dict[str, list[str]],
    selected_order: list[str],
    ctx: str,
) -> list[str]:
    if seeds_spec == "selected":
        seed_ids = list(selected_order)
    elif isinstance(seeds_spec, str) and seeds_spec.startswith("role:"):
        seed_ids = list(role_members[seeds_spec[5:]])
    else:
        seed_ids = [str(s).strip() for s in seeds_spec]  # type: ignore[union-attr]
    if not seed_ids:
        raise ValueError(f"{ctx} resolved zero seed IDs for seeds={seeds_spec!r}")
    return seed_ids


def _scalar_col_tuple(rec: dict, cols: list[str]) -> tuple[str, ...] | None:
    vals: list[str] = []
    for c in cols:
        raw = rec.get(c)
        if raw is None or isinstance(raw, (list, tuple, set, frozenset, dict)):
            return None
        s = str(raw).strip()
        if not s or s.lower() in MISSING_TOKENS:
            return None
        vals.append(s)
    return tuple(vals)


def _apply_partition_filters(
    candidates: list[str],
    raw_rules: object,
    *,
    invert: bool,
    attrs: dict[str, dict],
    panels_by_id: dict[str, set[str]],
    role_members: dict[str, list[str]],
    selected_order: list[str],
    ctx: str,
) -> list[str]:
    rules = _normalize_partition_rules(raw_rules)
    cur = list(candidates)
    for j, rule in enumerate(rules):
        rctx = ctx if isinstance(raw_rules, dict) else f"{ctx}[{j}]"
        seed_ids = _resolve_seed_list(rule["seeds"], role_members, selected_order, rctx)
        missing_seeds = [s for s in seed_ids if s not in attrs]
        if missing_seeds:
            raise ValueError(f"{rctx} seed ID(s) not present in universe: {missing_seeds[:5]}")
        cols = _partition_rule_cols(rule)
        allow_missing = bool(rule.get("allow_missing", False)) if invert else False

        is_multi = (
            len(cols) == 1
            and (
                cols[0] in MULTI_TOKEN_COLS
                or any(isinstance(attrs[s].get(cols[0]), (list, tuple, set, frozenset)) for s in seed_ids)
            )
        )
        if is_multi:
            col = cols[0]

            def _toks(pid: str) -> set[str]:
                if col == "panels":
                    return set(panels_by_id.get(pid, ()))
                return _split_tokens(attrs[pid].get(col))

            seed_tokens: set[str] = set()
            for s in seed_ids:
                seed_tokens.update(_toks(s))
            if not seed_tokens:
                raise ValueError(f"{rctx}: zero seeds have a non-missing value for {col!r}")

            nxt: list[str] = []
            for cid in cur:
                ct = _toks(cid)
                if not ct:
                    if invert and allow_missing:
                        nxt.append(cid)
                elif invert:
                    if ct.isdisjoint(seed_tokens):
                        nxt.append(cid)
                else:
                    if not ct.isdisjoint(seed_tokens):
                        nxt.append(cid)
            cur = nxt
        else:
            seed_vals: set[tuple[str, ...]] = set()
            for s in seed_ids:
                tv = _scalar_col_tuple(attrs[s], cols)
                if tv is not None:
                    seed_vals.add(tv)
            if not seed_vals:
                raise ValueError(f"{rctx}: zero seeds have a non-missing value for {cols}")

            nxt = []
            for cid in cur:
                cv = _scalar_col_tuple(attrs[cid], cols)
                if cv is None:
                    if invert and allow_missing:
                        nxt.append(cid)
                elif invert:
                    if cv not in seed_vals:
                        nxt.append(cid)
                else:
                    if cv in seed_vals:
                        nxt.append(cid)
            cur = nxt
    return cur


def select_members(
    spec: dict,
    universe_ids: list[str],
    attrs: dict[str, dict],
    panels_by_id: dict[str, set[str]],
    *,
    embedding: dict | None,
    holds: set[tuple[str, str]],
    base_dir: Path | None,
    graph_topo: dict | None = None,
    complement_override: bool = False,
    seen_spec_paths: frozenset[Path] = frozenset(),
) -> dict:
    """Evaluate global exclude + ordered roles (and optional complement) and return selected members and stats."""
    if graph_topo is None:
        req = _spec_graph_requirement(spec)
        if req is not None:
            raise ValueError(
                f"Cohort spec uses graph-topology selector ({req}), which requires a graph "
                "(--panel or --registry; use 'graph'/'both' mode or pass --panel/--registry in 'bundle' mode)"
            )

    excluded: set[str] = set()
    exclude_provenance: list[dict] = []
    ex_spec = spec.get("exclude") or {}
    ex_explicit: set[str] = set()
    if "ids" in ex_spec:
        ex_explicit.update(s.strip() for s in ex_spec["ids"])
    if ex_spec.get("ids_file"):
        ex_path = _resolve_rel(ex_spec["ids_file"], base_dir)
        ex_ids = set(_load_id_list(ex_path))
        ex_explicit.update(ex_ids)
        exclude_provenance.append(dict(kind="exclude_ids", name=ex_path.name, count=str(len(ex_ids)), sha256=file_sha256(ex_path), note=str(ex_spec["ids_file"])))
    for raw_c in ex_spec.get("cohorts") or ():
        c_path = _resolve_rel(raw_c, base_dir)
        c_ids, resolved_f, c_sha = _load_cohort_ids(c_path)
        ex_explicit.update(c_ids)
        exclude_provenance.append(dict(kind="exclude_cohort", name=resolved_f.name, count=str(len(c_ids)), sha256=c_sha, note=str(raw_c)))
    for raw_s in ex_spec.get("specs") or ():
        s_path = _resolve_rel(raw_s, base_dir).resolve()
        if s_path in seen_spec_paths:
            raise ValueError(f"Cyclic exclude.specs reference detected: {s_path}")
        sub_spec, sub_sha, sub_base = load_spec(str(s_path))
        sub_sel = select_members(
            sub_spec,
            universe_ids,
            attrs,
            panels_by_id,
            embedding=embedding,
            holds=holds,
            base_dir=sub_base,
            graph_topo=graph_topo,
            complement_override=False,
            seen_spec_paths=seen_spec_paths | {s_path},
        )
        ex_explicit.update(sub_sel["selected_set"])
        exclude_provenance.append(dict(kind="exclude_spec", name=sub_spec["name"], count=str(len(sub_sel["selected_set"])), sha256=sub_sha, note=str(raw_s)))

    ex_where = _compile_where(ex_spec.get("where"), base_dir)
    ex_reserved = bool(ex_spec.get("reserved", False))

    for pid in universe_ids:
        if pid in ex_explicit:
            excluded.add(pid)
        elif ex_reserved and attrs[pid].get("_reserved"):
            excluded.add(pid)
        elif ex_where and _matches_where(pid, attrs[pid], panels_by_id[pid], ex_where):
            excluded.add(pid)

    eligible_ids = [pid for pid in universe_ids if pid not in excluded]
    selected_role: dict[str, str] = {}
    selected_rule: dict[str, int] = {}
    selected_dist: dict[str, float] = {}
    selected_cap_group: dict[str, str] = {}
    selected_order: list[str] = []
    role_members: dict[str, list[str]] = {}
    role_stats: list[dict] = []

    for r_idx, r_spec in enumerate(spec["roles"]):
        rname = r_spec["role"].strip()
        where = _compile_where(r_spec.get("where"), base_dir)

        matched = [
            pid for pid in eligible_ids
            if pid not in selected_role and _matches_where(pid, attrs[pid], panels_by_id[pid], where)
        ]

        if r_spec.get("same_as") is not None:
            matched = _apply_partition_filters(
                matched,
                r_spec["same_as"],
                invert=False,
                attrs=attrs,
                panels_by_id=panels_by_id,
                role_members=role_members,
                selected_order=selected_order,
                ctx=f"roles[{r_idx}].same_as",
            )
        if r_spec.get("different_from") is not None:
            matched = _apply_partition_filters(
                matched,
                r_spec["different_from"],
                invert=True,
                attrs=attrs,
                panels_by_id=panels_by_id,
                role_members=role_members,
                selected_order=selected_order,
                ctx=f"roles[{r_idx}].different_from",
            )

        nb_dists: dict[str, float] = {}
        rank_dists: dict[str, float] = {}
        if r_spec.get("neighbors") is not None:
            matched, nb_dists = _select_neighbors(
                matched,
                r_spec["neighbors"],
                role_members=role_members,
                selected_order=selected_order,
                embedding=embedding,
                holds=holds,
                base_dir=base_dir,
            )
            rank_dists = nb_dists
        elif r_spec.get("graph_neighbors") is not None:
            matched, rank_dists = _select_graph_neighbors(
                matched,
                r_spec["graph_neighbors"],
                role_members=role_members,
                selected_order=selected_order,
                graph_topo=graph_topo,
                holds=holds,
                excluded=excluded,
            )

        cap_dropped = 0
        cap_groups: dict[str, str] = {}
        if r_spec.get("cap") is not None:
            matched, cap_groups, cap_dropped = _apply_cap(matched, r_spec["cap"], attrs, rank_dists)

        if r_spec.get("order_by") is not None or rank_dists:
            matched = _rank_candidates(
                matched,
                attrs,
                order_by=r_spec.get("order_by"),
                descending=r_spec.get("descending"),
                seed=r_spec.get("seed", 2026),
                nb_dists=rank_dists,
            )

        limit_dropped = 0
        if r_spec.get("limit") is not None and len(matched) > r_spec["limit"]:
            limit_dropped = len(matched) - r_spec["limit"]
            matched = matched[: r_spec["limit"]]

        role_members[rname] = list(matched)
        for pid in matched:
            selected_role[pid] = rname
            selected_rule[pid] = r_idx
            if pid in nb_dists:
                selected_dist[pid] = nb_dists[pid]
            if pid in cap_groups:
                selected_cap_group[pid] = cap_groups[pid]
            selected_order.append(pid)

        role_stats.append(dict(
            role=rname,
            rule_index=r_idx,
            selected=len(matched),
            cap_dropped=cap_dropped,
            limit_dropped=limit_dropped,
        ))

    do_complement = bool(spec.get("complement", False) or complement_override)
    base_selected_count = len(selected_order)
    if do_complement:
        base_set = set(selected_order)
        comp_order = [pid for pid in eligible_ids if pid not in base_set]
        if not comp_order:
            raise ValueError("Complement of cohort specification selected zero individuals")
        return dict(
            selected_order=comp_order,
            selected_set=set(comp_order),
            selected_role={pid: "complement" for pid in comp_order},
            selected_rule={pid: 0 for pid in comp_order},
            selected_dist={},
            selected_cap_group={},
            role_stats=[dict(role="complement", rule_index=0, selected=len(comp_order), cap_dropped=0, limit_dropped=0)],
            excluded_count=len(excluded),
            universe_count=len(universe_ids),
            complement=True,
            base_selected_count=base_selected_count,
            exclude_provenance=exclude_provenance,
        )

    if not selected_order:
        raise ValueError("Cohort specification selected zero individuals")

    return dict(
        selected_order=selected_order,
        selected_set=set(selected_order),
        selected_role=selected_role,
        selected_rule=selected_rule,
        selected_dist=selected_dist,
        selected_cap_group=selected_cap_group,
        role_stats=role_stats,
        excluded_count=len(excluded),
        universe_count=len(universe_ids),
        complement=False,
        base_selected_count=base_selected_count,
        exclude_provenance=exclude_provenance,
    )


def _parse_lineage_sources(raw_items: list[str] | None) -> dict[str, tuple[Path, Path]]:
    out: dict[str, tuple[Path, Path]] = {}
    for item in raw_items or ():
        if "=" not in item:
            raise ValueError(f"Invalid --lineage-source {item!r}; expected NETWORK=PANEL_JSONL:LINEAGES_JSONL")
        net, rhs = item.split("=", 1)
        if ":" not in rhs:
            raise ValueError(f"Invalid --lineage-source {item!r}; expected NETWORK=PANEL_JSONL:LINEAGES_JSONL")
        p_str, l_str = rhs.split(":", 1)
        out[_req_label(net, "lineage source network")] = (Path(p_str), Path(l_str))
    return out


def _resolve_graph_inputs(args: argparse.Namespace) -> tuple[Path, Path | None, Path | None, Path | None, Path | None]:
    reg: Path | None = getattr(args, "registry", None)
    panel_p: Path | None = getattr(args, "panel", None)
    ped_p: Path | None = getattr(args, "pedigrees", None)
    lin_p: Path | None = getattr(args, "lineages", None)
    proj_p: Path | None = getattr(args, "projection", None)

    if reg is not None:
        if panel_p is None:
            panel_p = reg / "merged.jsonl"
        if ped_p is None and (reg / "context" / "merged" / "pedigrees.jsonl").is_file():
            ped_p = reg / "context" / "merged" / "pedigrees.jsonl"
        if lin_p is None and (reg / "context" / "merged" / "lineages.jsonl").is_file():
            lin_p = reg / "context" / "merged" / "lineages.jsonl"
        if proj_p is None and (reg / "context" / "merged" / "projection.jsonl").is_file():
            proj_p = reg / "context" / "merged" / "projection.jsonl"
    if panel_p is None:
        raise ValueError("Specify either --panel FILE or --registry DIR")
    return panel_p, ped_p, lin_p, proj_p, reg


def run_cohort(args: argparse.Namespace) -> int:
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError(f"Output directory {args.out} already exists and is non-empty; choose a fresh directory")

    spec, spec_sha, base_dir = load_spec(args.spec)
    mode = args.cmd

    bundle = load_bundle_dir(args.bundle) if mode in ("bundle", "both") else None
    graph = None
    ped_records = None
    births = None
    holds: set[tuple[str, str]] = set()
    lin_p = None
    proj_p = None
    reg_dir = None
    sources_map = _parse_lineage_sources(getattr(args, "lineage_source", None))

    if getattr(args, "complement", False) and not spec.get("complement", False):
        spec = dict(spec, complement=True)
        spec_sha = digest_obj(spec)

    if mode in ("graph", "both"):
        panel_p, ped_p, lin_p, proj_p, reg_dir = _resolve_graph_inputs(args)
        graph = load_panel_jsonl(panel_p)
        if ped_p is not None:
            ped_records, births, holds = load_pedigrees_jsonl(ped_p, graph["digest"])
    else:
        if getattr(args, "registry", None) is not None or getattr(args, "panel", None) is not None:
            panel_p, ped_p, _, _, reg_dir = _resolve_graph_inputs(args)
            graph = load_panel_jsonl(panel_p)
            if ped_p is not None:
                ped_records, births, holds = load_pedigrees_jsonl(ped_p, graph["digest"])
        elif getattr(args, "pedigrees", None) is not None:
            ped_records, births, holds = load_pedigrees_jsonl(args.pedigrees, None)

    mem_p: Path | None = getattr(args, "membership", None)
    if mem_p is None and reg_dir is not None and (reg_dir / "membership.tsv").is_file():
        mem_p = reg_dir / "membership.tsv"
    membership, membership_maps = _load_membership(mem_p) if mem_p is not None else (None, None)
    extra_meta = _load_extra_metadata(args.metadata) if getattr(args, "metadata", None) is not None else None

    emb = None
    if getattr(args, "embedding", None) is not None:
        expected_snp = bundle["digests"]["markers.snp"] if bundle is not None else None
        emb = load_embedding_npz(args.embedding, expected_snp_sha256=expected_snp)

    graph_topo = build_graph_topology(graph, ped_records, holds)
    sync = getattr(args, "sync", "strict") if mode == "both" else "independent"
    universe_ids, attrs, panels_by_id = build_universe(
        mode=mode,
        bundle=bundle,
        graph=graph,
        sync=sync,
        membership=membership,
        membership_maps=membership_maps,
        extra_meta=extra_meta,
        births=births,
        embedding=emb,
        graph_topo=graph_topo,
    )

    source = getattr(args, "date_source", "legacy")
    date_path = getattr(args, "dates", None)
    if date_path and source == "legacy":
        raise ValueError("Use --date-source birth or burial with --dates")
    if source != "legacy":
        if graph is None:
            raise ValueError("Calendar bounds require a panel or registry")
        from genetic_network.chronology import date_intervals, read_dates
        birth_rows = [r for r in ped_records or () if r["kind"] == "birth"]
        by_person = {r["person"]: r for r in birth_rows}
        if len(by_person) != len(birth_rows):
            raise ValueError("Repeated birth row")
        dates = read_dates(date_path)
        if date_path and not dates:
            raise ValueError("Empty calendar file")
        bounds = date_intervals(graph["people_by_id"], by_person, dates, graph["digest"], source)
        for pid, rec in attrs.items():
            rec[_CALENDAR_INTERVAL] = bounds.get(pid)

    root_spec_paths = frozenset({Path(args.spec).resolve()}) if args.spec != "-" else frozenset()
    sel = select_members(
        spec,
        universe_ids,
        attrs,
        panels_by_id,
        embedding=emb,
        holds=holds,
        base_dir=base_dir,
        graph_topo=graph_topo,
        complement_override=bool(getattr(args, "complement", False)),
        seen_spec_paths=root_spec_paths,
    )

    if mode == "both" and sync == "strict":
        assert bundle is not None and graph is not None
        missing_b = sorted(pid for pid in sel["selected_set"] if pid not in bundle["row_by_id"])
        missing_g = sorted(pid for pid in sel["selected_set"] if pid not in graph["people_by_id"])
        if missing_b or missing_g:
            raise ValueError(
                f"--sync strict failed: {len(missing_b)} selected ID(s) missing from bundle ({missing_b[:5]}), "
                f"{len(missing_g)} missing from graph ({missing_g[:5]}). "
                "Use --sync intersection or --sync independent to allow partial overlap."
            )

    args.out.mkdir(parents=True, exist_ok=True)
    comp_note = f" complement=1 base_selected={sel['base_selected_count']}" if sel["complement"] else ""
    manifest: list[dict] = [
        dict(kind="spec", name=spec["name"], count=str(len(spec["roles"])), sha256=spec_sha, note=f"mode={mode} sync={sync}{comp_note}"),
        dict(
            kind="summary",
            name="selection",
            count=str(len(sel["selected_order"])),
            sha256="",
            note=f"universe={sel['universe_count']} excluded={sel['excluded_count']}{comp_note}",
        ),
    ]
    if source != "legacy":
        manifest.append(dict(kind="input", name="date_overlap", count=str(len(bounds)),
                             sha256=file_sha256(date_path) if date_path else "",
                             note=f"source={source} overrides={len(dates)}"))
        if ped_p is not None:
            manifest.append(dict(kind="input", name="pedigrees", count=str(len(birth_rows)),
                                 sha256=file_sha256(ped_p), note="birth records"))
    manifest.extend(sel["exclude_provenance"])
    for st in sel["role_stats"]:
        manifest.append(
            dict(
                kind="role",
                name=st["role"],
                count=str(st["selected"]),
                sha256="",
                note=f"rule_index={st['rule_index']} cap_dropped={st['cap_dropped']} limit_dropped={st['limit_dropped']}",
            )
        )

    if bundle is not None:
        manifest.append(
            dict(
                kind="input",
                name="bundle",
                count=str(len(bundle["rows"])),
                sha256=bundle["digests"]["panel.npz"],
                note=f"panel_tsv={bundle['digests']['panel.tsv'][:12]} markers_snp={bundle['digests']['markers.snp'][:12]}",
            )
        )
        manifest.extend(
            write_bundle_outputs(bundle, sel["selected_set"], sel["selected_role"], panels_by_id, args.out)
        )

    if graph is not None:
        manifest.append(
            dict(
                kind="input",
                name="graph",
                count=str(len(graph["people"])),
                sha256=graph["digest"],
                note=f"links={len(graph['links'])} union={int(graph['is_union'])}",
            )
        )
    if graph is not None and mode in ("graph", "both"):
        manifest.extend(
            write_graph_outputs(
                graph=graph,
                spec=spec,
                spec_sha256=spec_sha,
                selected_set=sel["selected_set"],
                selected_role=sel["selected_role"],
                pedigrees_records=ped_records,
                lineages_path=lin_p,
                projection_path=proj_p,
                registry_dir=reg_dir,
                sources_map=sources_map,
                out_dir=args.out,
            )
        )

        if date_path:
            digest = next(r["sha256"] for r in manifest if r["name"] == "panel.jsonl")
            retained = [dict(r, release=digest) for r in dates if r["person"] in sel["selected_set"]]
            if retained:
                path = args.out / "date_overrides.tsv"
                _write_tsv(path, retained, list(dates[0]))
                manifest.append(dict(kind="output", name=path.name, count=str(len(retained)),
                                     sha256=file_sha256(path), note="reviewed calendar rows"))

    if emb is not None:
        manifest.append(
            dict(kind="input", name="embedding", count=str(len(emb["gids"])), sha256=emb["sha256"], note="")
        )

    # Write canonical cohort_spec.json and cohort_members.tsv
    spec_out = args.out / "cohort_spec.json"
    spec_out.write_text(json.dumps(spec, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    manifest.append(dict(kind="output", name="cohort_spec.json", count="1", sha256=file_sha256(spec_out), note=f"canonical={spec_sha[:12]}"))

    member_rows: list[dict] = []
    for pid in sel["selected_order"]:
        rec = attrs[pid]
        member_rows.append(
            dict(
                id=pid,
                master_id=str(rec.get("master_id", "")),
                cohort_role=sel["selected_role"][pid],
                rule_index=str(sel["selected_rule"][pid]),
                source_panels=",".join(sorted(panels_by_id.get(pid, ()))),
                neighbor_distance=f"{sel['selected_dist'][pid]:.6f}" if pid in sel["selected_dist"] else "",
                cap_group=sel["selected_cap_group"].get(pid, ""),
                in_bundle=str(int(bundle is not None and pid in bundle["row_by_id"])),
                in_graph=str(int(graph is not None and pid in graph["people_by_id"])),
            )
        )
    members_p = args.out / "cohort_members.tsv"
    _write_tsv(
        members_p,
        member_rows,
        ["id", "master_id", "cohort_role", "rule_index", "source_panels", "neighbor_distance", "cap_group", "in_bundle", "in_graph"],
    )
    manifest.append(dict(kind="output", name="cohort_members.tsv", count=str(len(member_rows)), sha256=file_sha256(members_p), note=""))

    _write_tsv(args.out / "cohort_manifest.tsv", manifest, ["kind", "name", "count", "sha256", "note"])
    print(
        f"Selected cohort {spec['name']!r} ({mode}) -> {args.out}: "
        f"{len(sel['selected_order'])} profiles (spec={spec_sha[:12]}...)"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def _add_common(p: argparse.ArgumentParser) -> None:
        p.add_argument("--spec", required=True, help="Path to cohort_schema: 1 JSON spec (or '-' for stdin)")
        p.add_argument("--complement", action="store_true",
                       help="Select the complement of the spec's roles within the non-excluded universe")
        p.add_argument("--date-source", choices=("legacy", "birth", "burial"), default="legacy",
                       help="choose the bounds used by date_overlap")
        p.add_argument("--dates", type=Path, help="reviewed calendar TSV bound to the input graph")
        p.add_argument("--metadata", type=Path, help="Optional extra metadata TSV keyed by genetic_id/id")
        p.add_argument("--membership", type=Path, help="Optional genetic-networks membership.tsv for panel filters")
        p.add_argument("--embedding", type=Path, help="Optional prescreen_global.py embedding.npz for neighbors selectors")
        p.add_argument("--out", type=Path, required=True, help="Fresh output cohort directory")

    def _add_graph_args(p: argparse.ArgumentParser) -> None:
        p.add_argument("--registry", type=Path, help="Optional genetic-networks release directory (auto-discovers merged.jsonl & context)")
        p.add_argument("--panel", type=Path, help="Source schema: 1 panel.jsonl (or merged.jsonl)")
        p.add_argument("--pedigrees", type=Path, help="Optional source pedigrees.jsonl bound to panel")
        p.add_argument("--lineages", type=Path, help="Optional source lineages.jsonl (standalone or union mapping)")
        p.add_argument("--projection", type=Path, help="Optional source projection.jsonl bound to panel & lineages")
        p.add_argument(
            "--lineage-source",
            action="append",
            help="Explicit union lineage source NETWORK=PANEL_JSONL:LINEAGES_JSONL (repeatable; inferred automatically under --registry)",
        )

    p_b = sub.add_parser("bundle", help="Select a cohort from a packed Adaptive Kinship genotype bundle")
    p_b.add_argument("--bundle", type=Path, required=True, help="Input packed bundle directory")
    p_b.add_argument("--registry", type=Path, help="Optional genetic-networks release directory for graph-topology/panel filtering only")
    p_b.add_argument("--panel", type=Path, help="Optional schema: 1 panel.jsonl for graph-topology filtering only")
    p_b.add_argument("--pedigrees", type=Path, help="Optional pedigrees.jsonl for hold exclusion, family components, and birth intervals")
    _add_common(p_b)

    p_g = sub.add_parser("graph", help="Select a standalone schema: 1 cohort from a panel or merged registry")
    _add_graph_args(p_g)
    _add_common(p_g)

    p_both = sub.add_parser("both", help="Select synchronized genotype bundle + schema: 1 graph into one cohort directory")
    p_both.add_argument("--bundle", type=Path, required=True, help="Input packed bundle directory")
    p_both.add_argument(
        "--sync",
        choices=("strict", "intersection", "independent"),
        default="strict",
        help="How to reconcile bundle vs graph membership (default: strict)",
    )
    _add_graph_args(p_both)
    _add_common(p_both)

    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    return run_cohort(args)


if __name__ == "__main__":
    raise SystemExit(main())
