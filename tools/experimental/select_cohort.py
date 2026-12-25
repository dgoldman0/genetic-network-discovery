#!/usr/bin/env python3
"""Experimental declarative cohort selector for packed genotype bundles and schema: 1 networks.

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
from collections import Counter, defaultdict, deque
import csv
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
import math
from pathlib import Path
import random
import re
import sys

MISSING_TOKENS = frozenset({"", "na", "n/a", "..", "none", "null", "-"})

TOP_KEYS = frozenset({"cohort_schema", "name", "description", "roles", "exclude", "graph", "complement"})
ROLE_KEYS = frozenset({"role", "where", "same_as", "different_from", "neighbors", "graph_neighbors", "cap", "limit", "order_by", "descending", "seed"})
WHERE_KEYS = frozenset({
    "ids", "ids_file", "panels_any", "panels_all", "panels_none",
    "columns_in", "columns_not_in", "ranges", "allow_missing_ranges",
    "date_overlap", "roots_only", "linked_only",
    "singletons_only", "family_singletons_only", "not",
})
NEIGHBOR_KEYS = frozenset({
    "seeds", "mode", "k", "max_distance", "min_ratio", "mutual_min_ratio",
    "exclude_held", "exclude_pairs_file",
})
GRAPH_NEIGHBOR_KEYS = frozenset({"seeds", "edges", "hops", "exclude_held"})
PARTITION_SAME_KEYS = frozenset({"seeds", "col", "cols"})
PARTITION_DIFF_KEYS = frozenset({"seeds", "col", "cols", "allow_missing"})
MULTI_TOKEN_COLS = frozenset({"panels", "source_networks", "map_ids"})
CAP_KEYS = frozenset({"group_col", "max_per_group", "order_by", "descending", "seed", "uncapped_if_missing"})
EXCLUDE_KEYS = frozenset({"ids", "ids_file", "cohorts", "specs", "where", "reserved"})
GRAPH_KEYS = frozenset({"name", "min_cm", "include_participants", "include_all_participants", "include_proposals", "keep_cross_map_tags"})
GRAPH_DERIVED_COLS = frozenset({
    "link_degree", "link_component_id", "link_component_size",
    "family_degree", "family_component_id", "family_component_size",
})
CROSSWALK_FIELDS = ("crosswalk", "crosswalk_source", "crosswalk_sha256")


def encode_canonical(obj: object) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def decode_strict(text: str) -> object:
    def _unique(items: list[tuple[str, object]]) -> dict[str, object]:
        out = dict(items)
        if len(out) != len(items):
            raise ValueError("Repeated JSON key")
        return out

    return json.loads(text, object_pairs_hook=_unique)


def digest_obj(obj: object) -> str:
    return sha256(encode_canonical(obj).encode("utf-8")).hexdigest()


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _req_label(val: object, what: str) -> str:
    if not isinstance(val, str) or not val.strip() or not val.isprintable():
        raise ValueError(f"Invalid {what}: {val!r}")
    return val.strip()


def _check_keys(obj: dict, allowed: frozenset[str], context: str) -> None:
    if not isinstance(obj, dict):
        raise ValueError(f"{context} must be a JSON object")
    extra = sorted(set(obj) - allowed)
    if extra:
        raise ValueError(f"Unknown key(s) in {context}: {', '.join(extra)}")


def _parse_float(val: object) -> float | None:
    if val is None:
        return None
    if isinstance(val, bool):
        return None
    if isinstance(val, (int, float)):
        f = float(val)
        return f if math.isfinite(f) else None
    s = str(val).strip()
    if not s or s.lower() in MISSING_TOKENS:
        return None
    try:
        f = float(s)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _parse_decimal_str(raw: object, what: str) -> str:
    try:
        d = Decimal(str(raw).strip())
    except InvalidOperation as e:
        raise ValueError(f"Invalid decimal for {what}: {raw!r}") from e
    if not d.is_finite():
        raise ValueError(f"Non-finite decimal for {what}: {raw!r}")
    norm = format(d.normalize(), "f")
    if "." in norm:
        norm = norm.rstrip("0").rstrip(".")
    return norm if norm else "0"


def _read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        if not rd.fieldnames:
            raise ValueError(f"Empty or headerless TSV: {path}")
        return list(rd.fieldnames), list(rd)


def _write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in fields})


def _resolve_rel(raw_path: str, base_dir: Path | None) -> Path:
    p = Path(raw_path)
    if p.is_absolute() or base_dir is None:
        return p
    return base_dir / p


def _load_id_list(path: Path) -> list[str]:
    if not path.is_file():
        raise FileNotFoundError(f"ID list file not found: {path}")
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines()]
    nonempty = [ln for ln in lines if ln and not ln.startswith("#")]
    if not nonempty:
        return []
    if "\t" in nonempty[0]:
        fields, rows = _read_tsv(path)
        id_col = next((c for c in ("genetic_id", "id", "person") if c in fields), fields[0])
        out = []
        for r in rows:
            v = (r.get(id_col) or "").strip()
            if v and v.lower() not in MISSING_TOKENS:
                out.append(v)
        return out
    return [ln.split()[0] for ln in nonempty]


def _load_pair_file(path: Path) -> set[tuple[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Exclude pairs file not found: {path}")
    fields, rows = _read_tsv(path)
    if {"a", "b"} <= set(fields):
        ca, cb = "a", "b"
    elif {"id1", "id2"} <= set(fields):
        ca, cb = "id1", "id2"
    elif len(fields) >= 2:
        ca, cb = fields[0], fields[1]
    else:
        raise ValueError(f"Expected two columns in {path}")
    pairs: set[tuple[str, str]] = set()
    for r in rows:
        a, b = (r.get(ca) or "").strip(), (r.get(cb) or "").strip()
        if a and b and a != b:
            pairs.add((a, b) if a < b else (b, a))
    return pairs


def _split_tokens(raw: object) -> set[str]:
    if raw is None:
        return set()
    if isinstance(raw, (list, tuple, set, frozenset)):
        return {str(x).strip() for x in raw if str(x).strip()}
    s = str(raw).strip()
    if not s or s.lower() in MISSING_TOKENS:
        return set()
    return {tok.strip() for tok in re.split(r"[,;]", s) if tok.strip()}


def _canonical_panel_digest(records: list[dict]) -> str:
    payload = "".join(encode_canonical(r) + "\n" for r in records)
    return sha256(payload.encode("utf-8")).hexdigest()


def _load_cohort_ids(path: Path) -> tuple[set[str], Path, str]:
    """Load individual IDs from a cohort directory, cohort_members.tsv, panel.tsv, or panel.jsonl."""
    target = path
    if target.is_dir():
        for cand in ("cohort_members.tsv", "panel.jsonl", "panel.tsv"):
            if (target / cand).is_file():
                target = target / cand
                break
        else:
            raise FileNotFoundError(
                f"Cohort directory {path} contains none of cohort_members.tsv, panel.jsonl, or panel.tsv"
            )
    if not target.is_file():
        raise FileNotFoundError(f"Cohort file not found: {target}")
    sha = file_sha256(target)
    if target.suffix == ".jsonl":
        ids: set[str] = set()
        for ln in target.read_text(encoding="utf-8").splitlines():
            if not ln.strip():
                continue
            row = decode_strict(ln)
            if isinstance(row, dict) and row.get("kind") == "person":
                ids.add(_req_label(row.get("id"), f"{target}:person.id"))
        return ids, target, sha
    return set(_load_id_list(target)), target, sha


def _validate_seeds(seeds: object, ctx: str, idx: int, seen_roles: set[str]) -> None:
    if isinstance(seeds, str):
        if seeds != "selected":
            if not seeds.startswith("role:"):
                raise ValueError(f"{ctx}.seeds string must be 'selected' or 'role:<name>'")
            target_role = seeds[5:]
            if target_role not in seen_roles:
                raise ValueError(
                    f"{ctx}.seeds references unknown or later role {target_role!r}; "
                    "roles are evaluated in order"
                )
        elif idx == 0:
            raise ValueError(f"{ctx}.seeds='selected' requires at least one earlier role")
    elif isinstance(seeds, list) and seeds and all(isinstance(s, str) and s.strip() for s in seeds):
        pass
    else:
        raise ValueError(f"{ctx}.seeds must be a non-empty ID list, 'selected', or 'role:<name>'")


def _where_graph_requirement(where: dict | None, context: str) -> str | None:
    if not where:
        return None
    for bkey in ("linked_only", "singletons_only", "family_singletons_only"):
        if where.get(bkey):
            return f"{context}.{bkey}"
    for mkey in ("columns_in", "columns_not_in", "ranges"):
        for col in (where.get(mkey) or {}):
            if col in GRAPH_DERIVED_COLS:
                return f"{context}.{mkey}[{col!r}]"
    if where.get("not"):
        return _where_graph_requirement(where["not"], f"{context}.not")
    return None


def _normalize_partition_rules(raw: object) -> list[dict]:
    if raw is None:
        return []
    if isinstance(raw, dict):
        return [raw]
    if isinstance(raw, list):
        return raw
    return []


def _partition_rule_cols(rule: dict) -> list[str]:
    if "col" in rule and rule["col"] is not None:
        return [str(rule["col"]).strip()]
    return [str(c).strip() for c in (rule.get("cols") or ())]


def _validate_partition_rules(
    raw: object,
    ctx: str,
    idx: int,
    seen_roles: set[str],
    *,
    allow_missing_opt: bool,
) -> None:
    if isinstance(raw, dict):
        items = [raw]
    elif isinstance(raw, list) and raw:
        items = raw
    else:
        raise ValueError(f"{ctx} must be a JSON object or non-empty list of objects")
    allowed = PARTITION_DIFF_KEYS if allow_missing_opt else PARTITION_SAME_KEYS
    for j, item in enumerate(items):
        ictx = ctx if isinstance(raw, dict) else f"{ctx}[{j}]"
        _check_keys(item, allowed, ictx)
        _validate_seeds(item.get("seeds"), ictx, idx, seen_roles)
        has_col = "col" in item and item["col"] is not None
        has_cols = "cols" in item and item["cols"] is not None
        if has_col == has_cols:
            raise ValueError(f"{ictx} must specify exactly one of 'col' or 'cols'")
        if has_col:
            _req_label(item["col"], f"{ictx}.col")
        else:
            cols = item["cols"]
            if not isinstance(cols, list) or not cols or not all(isinstance(c, str) and c.strip() for c in cols):
                raise ValueError(f"{ictx}.cols must be a non-empty list of non-empty column names")
        if allow_missing_opt and "allow_missing" in item and not isinstance(item["allow_missing"], bool):
            raise ValueError(f"{ictx}.allow_missing must be a boolean")


def _spec_graph_requirement(spec: dict) -> str | None:
    ex = spec.get("exclude") or {}
    req = _where_graph_requirement(ex.get("where"), "exclude.where")
    if req:
        return req
    for idx, r in enumerate(spec.get("roles") or ()):
        ctx = f"roles[{idx}]"
        req = _where_graph_requirement(r.get("where"), f"{ctx}.where")
        if req:
            return req
        for pk in ("same_as", "different_from"):
            for rule in _normalize_partition_rules(r.get(pk)):
                for col in _partition_rule_cols(rule):
                    if col in GRAPH_DERIVED_COLS:
                        return f"{ctx}.{pk}[{col!r}]"
        if r.get("graph_neighbors") is not None:
            return f"{ctx}.graph_neighbors"
        cap = r.get("cap") or {}
        if cap.get("group_col") in GRAPH_DERIVED_COLS:
            return f"{ctx}.cap.group_col={cap['group_col']!r}"
        if cap.get("order_by") in GRAPH_DERIVED_COLS:
            return f"{ctx}.cap.order_by={cap['order_by']!r}"
        if r.get("order_by") in GRAPH_DERIVED_COLS:
            return f"{ctx}.order_by={r['order_by']!r}"
    return None


def _validate_where(where: object, context: str) -> dict:
    if where is None:
        return {}
    _check_keys(where, WHERE_KEYS, context)
    out = dict(where)
    for list_key in ("ids", "panels_any", "panels_all", "panels_none", "allow_missing_ranges"):
        if list_key in out:
            v = out[list_key]
            if not isinstance(v, list) or not all(isinstance(x, str) and x.strip() for x in v):
                raise ValueError(f"{context}.{list_key} must be a list of non-empty strings")
    if "ids_file" in out and out["ids_file"] is not None:
        _req_label(out["ids_file"], f"{context}.ids_file")
    for map_key in ("columns_in", "columns_not_in"):
        if map_key in out:
            m = out[map_key]
            if not isinstance(m, dict):
                raise ValueError(f"{context}.{map_key} must be an object mapping column -> list of strings")
            for k, vals in m.items():
                _req_label(k, f"{context}.{map_key} key")
                if not isinstance(vals, list) or not vals:
                    raise ValueError(f"{context}.{map_key}[{k!r}] must be a non-empty list")
    if "ranges" in out:
        rm = out["ranges"]
        if not isinstance(rm, dict):
            raise ValueError(f"{context}.ranges must be an object mapping column -> [lo, hi]")
        for k, bounds in rm.items():
            _req_label(k, f"{context}.ranges key")
            if not isinstance(bounds, list) or len(bounds) != 2:
                raise ValueError(f"{context}.ranges[{k!r}] must be [lo, hi]")
            lo, hi = bounds
            if lo is None and hi is None:
                raise ValueError(f"{context}.ranges[{k!r}] cannot have both bounds null")
            if lo is not None and _parse_float(lo) is None:
                raise ValueError(f"{context}.ranges[{k!r}] invalid lower bound {lo!r}")
            if hi is not None and _parse_float(hi) is None:
                raise ValueError(f"{context}.ranges[{k!r}] invalid upper bound {hi!r}")
            if lo is not None and hi is not None and float(lo) > float(hi):
                raise ValueError(f"{context}.ranges[{k!r}] lower bound > upper bound")
    if "date_overlap" in out and out["date_overlap"] is not None:
        ov = out["date_overlap"]
        if not isinstance(ov, list) or len(ov) != 2 or (ov[0] is None and ov[1] is None):
            raise ValueError(f"{context}.date_overlap must be [early_ce, late_ce] with at least one bound")
        lo, hi = _parse_float(ov[0]) if ov[0] is not None else None, _parse_float(ov[1]) if ov[1] is not None else None
        if (ov[0] is not None and lo is None) or (ov[1] is not None and hi is None):
            raise ValueError(f"{context}.date_overlap bounds must be finite numbers or null")
        if lo is not None and hi is not None and lo > hi:
            raise ValueError(f"{context}.date_overlap lower bound > upper bound")
    for bkey in ("roots_only", "linked_only", "singletons_only", "family_singletons_only"):
        if bkey in out and not isinstance(out[bkey], bool):
            raise ValueError(f"{context}.{bkey} must be a boolean")
    if "not" in out and out["not"] is not None:
        if not isinstance(out["not"], dict) or not out["not"]:
            raise ValueError(f"{context}.not must be a non-empty where object")
        out["not"] = _validate_where(out["not"], f"{context}.not")
    return out


def validate_spec(spec: object) -> dict:
    _check_keys(spec, TOP_KEYS, "cohort spec")
    assert isinstance(spec, dict)
    if type(spec.get("cohort_schema")) is not int or spec["cohort_schema"] != 1:
        raise ValueError(f"Expected integer cohort_schema == 1, got {spec.get('cohort_schema')!r}")
    _req_label(spec.get("name"), "cohort spec name")
    if "description" in spec and spec["description"] is not None:
        if not isinstance(spec["description"], str):
            raise ValueError("cohort spec description must be a string")
    if "complement" in spec and not isinstance(spec["complement"], bool):
        raise ValueError("cohort spec complement must be a boolean")
    roles = spec.get("roles")
    if not isinstance(roles, list) or not roles:
        raise ValueError("cohort spec requires a non-empty 'roles' list")
    seen_roles: set[str] = set()
    for idx, r in enumerate(roles):
        ctx = f"roles[{idx}]"
        _check_keys(r, ROLE_KEYS, ctx)
        rname = _req_label(r.get("role"), f"{ctx}.role")
        if rname in seen_roles:
            raise ValueError(f"Duplicate role name in cohort spec: {rname!r}")
        _validate_where(r.get("where"), f"{ctx}.where")
        if "same_as" in r and r["same_as"] is not None:
            _validate_partition_rules(r["same_as"], f"{ctx}.same_as", idx, seen_roles, allow_missing_opt=False)
        if "different_from" in r and r["different_from"] is not None:
            _validate_partition_rules(r["different_from"], f"{ctx}.different_from", idx, seen_roles, allow_missing_opt=True)
        if r.get("neighbors") is not None and r.get("graph_neighbors") is not None:
            raise ValueError(f"{ctx} cannot specify both 'neighbors' and 'graph_neighbors'; use separate ordered roles")
        if "neighbors" in r and r["neighbors"] is not None:
            nb = r["neighbors"]
            _check_keys(nb, NEIGHBOR_KEYS, f"{ctx}.neighbors")
            _validate_seeds(nb.get("seeds"), f"{ctx}.neighbors", idx, seen_roles)
            mode = nb.get("mode", "mean")
            if mode not in ("mean", "per_seed", "centroid", "min"):
                raise ValueError(f"{ctx}.neighbors.mode must be one of mean, per_seed, centroid, min")
            k = nb.get("k")
            md = nb.get("max_distance")
            if k is None and md is None:
                raise ValueError(f"{ctx}.neighbors requires at least one of 'k' or 'max_distance'")
            if k is not None and (type(k) is not int or k < 1):
                raise ValueError(f"{ctx}.neighbors.k must be an integer >= 1")
            if md is not None:
                mdf = _parse_float(md)
                if mdf is None or mdf < 0:
                    raise ValueError(f"{ctx}.neighbors.max_distance must be a non-negative number")
            for rk in ("min_ratio", "mutual_min_ratio"):
                if rk in nb and nb[rk] is not None:
                    rv = _parse_float(nb[rk])
                    if rv is None or rv <= 0:
                        raise ValueError(f"{ctx}.neighbors.{rk} must be a positive number")
            if "exclude_held" in nb and not isinstance(nb["exclude_held"], bool):
                raise ValueError(f"{ctx}.neighbors.exclude_held must be a boolean")
            if "exclude_pairs_file" in nb and nb["exclude_pairs_file"] is not None:
                _req_label(nb["exclude_pairs_file"], f"{ctx}.neighbors.exclude_pairs_file")
        if "graph_neighbors" in r and r["graph_neighbors"] is not None:
            gn = r["graph_neighbors"]
            _check_keys(gn, GRAPH_NEIGHBOR_KEYS, f"{ctx}.graph_neighbors")
            _validate_seeds(gn.get("seeds"), f"{ctx}.graph_neighbors", idx, seen_roles)
            edges = gn.get("edges", "links")
            if edges not in ("links", "family"):
                raise ValueError(f"{ctx}.graph_neighbors.edges must be 'links' or 'family'")
            hops = gn.get("hops")
            if hops is not None and (type(hops) is not int or hops < 1):
                raise ValueError(f"{ctx}.graph_neighbors.hops must be null or an integer >= 1")
            if "exclude_held" in gn and not isinstance(gn["exclude_held"], bool):
                raise ValueError(f"{ctx}.graph_neighbors.exclude_held must be a boolean")
        if "cap" in r and r["cap"] is not None:
            cap = r["cap"]
            _check_keys(cap, CAP_KEYS, f"{ctx}.cap")
            _req_label(cap.get("group_col"), f"{ctx}.cap.group_col")
            mpg = cap.get("max_per_group")
            if type(mpg) is not int or mpg < 1:
                raise ValueError(f"{ctx}.cap.max_per_group must be an integer >= 1")
            if "order_by" in cap and cap["order_by"] is not None:
                _req_label(cap["order_by"], f"{ctx}.cap.order_by")
            if "descending" in cap and not isinstance(cap["descending"], bool):
                raise ValueError(f"{ctx}.cap.descending must be a boolean")
            if "seed" in cap and type(cap["seed"]) is not int:
                raise ValueError(f"{ctx}.cap.seed must be an integer")
            if "uncapped_if_missing" in cap and not isinstance(cap["uncapped_if_missing"], bool):
                raise ValueError(f"{ctx}.cap.uncapped_if_missing must be a boolean")
        if "limit" in r and r["limit"] is not None:
            if type(r["limit"]) is not int or r["limit"] < 1:
                raise ValueError(f"{ctx}.limit must be an integer >= 1")
        if "order_by" in r and r["order_by"] is not None:
            _req_label(r["order_by"], f"{ctx}.order_by")
        if "descending" in r and not isinstance(r["descending"], bool):
            raise ValueError(f"{ctx}.descending must be a boolean")
        if "seed" in r and type(r["seed"]) is not int:
            raise ValueError(f"{ctx}.seed must be an integer")
        seen_roles.add(rname)

    if "exclude" in spec and spec["exclude"] is not None:
        ex = spec["exclude"]
        _check_keys(ex, EXCLUDE_KEYS, "exclude")
        for list_k in ("ids", "cohorts", "specs"):
            if list_k in ex and (not isinstance(ex[list_k], list) or not all(isinstance(x, str) and x.strip() for x in ex[list_k])):
                raise ValueError(f"exclude.{list_k} must be a list of non-empty strings")
        if "ids_file" in ex and ex["ids_file"] is not None:
            _req_label(ex["ids_file"], "exclude.ids_file")
        if "where" in ex:
            _validate_where(ex["where"], "exclude.where")
        if "reserved" in ex and not isinstance(ex["reserved"], bool):
            raise ValueError("exclude.reserved must be a boolean")

    if "graph" in spec and spec["graph"] is not None:
        gr = spec["graph"]
        _check_keys(gr, GRAPH_KEYS, "graph")
        if "name" in gr and gr["name"] is not None:
            _req_label(gr["name"], "graph.name")
        if "min_cm" in gr and gr["min_cm"] is not None:
            if Decimal(_parse_decimal_str(gr["min_cm"], "graph.min_cm")) <= 0:
                raise ValueError("graph.min_cm must be positive")
        for bk in ("include_participants", "include_all_participants", "include_proposals", "keep_cross_map_tags"):
            if bk in gr and not isinstance(gr[bk], bool):
                raise ValueError(f"graph.{bk} must be a boolean")
    return spec


def load_spec(spec_arg: str) -> tuple[dict, str, Path | None]:
    if spec_arg == "-":
        raw = sys.stdin.read()
        base_dir = None
    else:
        p = Path(spec_arg)
        if not p.is_file():
            raise FileNotFoundError(f"Cohort spec not found: {p}")
        raw = p.read_text(encoding="utf-8")
        base_dir = p.resolve().parent
    spec = validate_spec(decode_strict(raw))
    return spec, digest_obj(spec), base_dir


def load_bundle_dir(bundle_dir: Path) -> dict:
    import numpy as np

    roster_p = bundle_dir / "panel.tsv"
    snp_p = bundle_dir / "markers.snp"
    npz_p = bundle_dir / "panel.npz"
    for p in (roster_p, snp_p, npz_p):
        if not p.is_file():
            raise FileNotFoundError(f"Bundle {bundle_dir} missing required file: {p.name}")

    digests = {
        "panel.tsv": file_sha256(roster_p),
        "markers.snp": file_sha256(snp_p),
        "panel.npz": file_sha256(npz_p),
    }
    fields, rows = _read_tsv(roster_p)
    if not {"genetic_id", "master_id"} <= set(fields):
        raise ValueError(f"{roster_p} must contain 'genetic_id' and 'master_id' columns")
    if not rows:
        raise ValueError(f"Empty panel.tsv in {bundle_dir}")

    with np.load(npz_p, allow_pickle=False) as z:
        if "snp_sha256" in z:
            declared = str(z["snp_sha256"])
            if declared != digests["markers.snp"]:
                raise ValueError(
                    f"Bundle {bundle_dir}: panel.npz snp_sha256 ({declared}) != markers.snp ({digests['markers.snp']})"
                )
        gids = [str(x) for x in z["genetic_id"]]
        pmat = np.array(z["packed_mat"], copy=True)

    if pmat.ndim != 2 or pmat.dtype != np.uint8:
        raise ValueError(f"Bundle {bundle_dir}: expected 2D uint8 packed_mat, got shape={pmat.shape} dtype={pmat.dtype}")
    if [r["genetic_id"] for r in rows] != gids:
        raise ValueError(f"Bundle {bundle_dir}: panel.tsv genetic_id order disagrees with panel.npz")
    if pmat.shape[0] != len(rows):
        raise ValueError(f"Bundle {bundle_dir}: packed_mat row count ({pmat.shape[0]}) != roster ({len(rows)})")

    return dict(
        dir=bundle_dir,
        fields=fields,
        rows=rows,
        row_by_id={r["genetic_id"]: (i, r) for i, r in enumerate(rows)},
        gids=gids,
        packed_mat=pmat,
        snp_path=snp_p,
        digests=digests,
    )


def load_panel_jsonl(panel_path: Path) -> dict:
    if not panel_path.is_file():
        raise FileNotFoundError(f"Panel JSONL not found: {panel_path}")
    records = [decode_strict(ln) for ln in panel_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if not records or not isinstance(records[0], dict):
        raise ValueError(f"Empty or malformed panel JSONL: {panel_path}")
    header = records[0]
    if header.get("kind") != "panel" or header.get("schema") != 1:
        raise ValueError(f"Expected schema: 1 panel header in {panel_path}")
    digest = _canonical_panel_digest(records)

    people: list[dict] = []
    people_by_id: dict[str, dict] = {}
    participants: list[dict] = []
    entries: list[dict] = []
    links: list[dict] = []
    proposals: list[dict] = []
    linked_ids: set[str] = set()
    active_maps_by_id: dict[str, set[str]] = defaultdict(set)

    for r in records[1:]:
        k = r.get("kind")
        if k == "person":
            pid = _req_label(r.get("id"), "person.id")
            if pid in people_by_id:
                raise ValueError(f"Duplicate person {pid!r} in {panel_path}")
            people.append(r)
            people_by_id[pid] = r
        elif k == "participant":
            participants.append(r)
        elif k == "entry":
            entries.append(r)
            mid = r.get("map_id")
            if isinstance(mid, str) and mid.strip():
                active_maps_by_id[r["origin"]].add(mid.strip())
        elif k == "link":
            links.append(r)
            linked_ids.add(r["a"])
            linked_ids.add(r["b"])
            mid = r.get("map_id")
            if isinstance(mid, str) and mid.strip():
                active_maps_by_id[r["a"]].add(mid.strip())
                active_maps_by_id[r["b"]].add(mid.strip())
        elif k == "proposal":
            proposals.append(r)
        else:
            raise ValueError(f"Unknown record kind {k!r} in {panel_path}")

    return dict(
        path=panel_path,
        header=header,
        digest=digest,
        sha256=file_sha256(panel_path),
        people=people,
        people_by_id=people_by_id,
        participants=participants,
        entries=entries,
        links=links,
        proposals=proposals,
        linked_ids=linked_ids,
        active_maps_by_id=dict(active_maps_by_id),
        is_union=any("networks" in p for p in people),
    )


def load_pedigrees_jsonl(path: Path, expected_release: str | None) -> tuple[list[dict], dict[str, tuple[int, int]], set[tuple[str, str]]]:
    if not path.is_file():
        raise FileNotFoundError(f"Pedigrees JSONL not found: {path}")
    records = [decode_strict(ln) for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    births: dict[str, tuple[int, int]] = {}
    holds: set[tuple[str, str]] = set()
    for r in records:
        if not isinstance(r, dict):
            raise ValueError(f"Malformed pedigree record in {path}")
        if expected_release is not None and r.get("release") != expected_release:
            raise ValueError(
                f"Pedigree release mismatch in {path}: {r.get('release')!r} != {expected_release!r}"
            )
        k = r.get("kind")
        if k == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))
        elif k == "arm" and r.get("evidence") == "hold":
            a, b = r["a"], r["b"]
            holds.add((a, b) if a < b else (b, a))
    return records, births, holds


def load_embedding_npz(path: Path, expected_snp_sha256: str | None = None) -> dict:
    import numpy as np

    if not path.is_file():
        raise FileNotFoundError(f"Embedding NPZ not found: {path}")
    with np.load(path, allow_pickle=False) as z:
        if "genetic_id" not in z or "embedding" not in z:
            raise ValueError(f"{path} must contain 'genetic_id' and 'embedding' arrays")
        if expected_snp_sha256 is not None and "snp_sha256" in z:
            emb_sha = str(z["snp_sha256"])
            if emb_sha != expected_snp_sha256:
                raise ValueError(
                    f"Embedding snp_sha256 ({emb_sha}) != bundle markers.snp ({expected_snp_sha256})"
                )
        gids = [str(x) for x in z["genetic_id"]]
        emb = np.asarray(z["embedding"], dtype=np.float64)
        r_all = np.asarray(z["r_all"], dtype=np.float32) if "r_all" in z else None
        n_called = np.asarray(z["n_called"], dtype=np.int32) if "n_called" in z else None
    if emb.ndim != 2 or emb.shape[0] != len(gids):
        raise ValueError(f"Embedding shape {emb.shape} disagrees with {len(gids)} genetic_ids")
    return dict(
        path=path,
        sha256=file_sha256(path),
        gids=gids,
        idx_by_id={g: i for i, g in enumerate(gids)},
        embedding=emb,
        r_all=r_all,
        n_called=n_called,
    )


def _load_membership(path: Path) -> tuple[dict[str, set[str]], dict[str, str]]:
    fields, rows = _read_tsv(path)
    id_col = next((c for c in ("id", "genetic_id") if c in fields), None)
    p_col = next((c for c in ("panels", "networks") if c in fields), None)
    if id_col is None or p_col is None:
        raise ValueError(f"{path} must contain id/genetic_id and panels/networks columns")
    out: dict[str, set[str]] = {}
    map_ids: dict[str, str] = {}
    has_map = "map_id" in fields
    for r in rows:
        pid = (r.get(id_col) or "").strip()
        if pid:
            out[pid] = _split_tokens(r.get(p_col))
            if has_map:
                mv = (r.get("map_id") or "").strip()
                if mv:
                    map_ids[pid] = mv
    return out, map_ids


def _load_extra_metadata(path: Path) -> dict[str, dict[str, str]]:
    fields, rows = _read_tsv(path)
    id_col = next((c for c in ("genetic_id", "id", "person") if c in fields), None)
    if id_col is None:
        raise ValueError(f"{path} must contain one of genetic_id, id, or person columns")
    out: dict[str, dict[str, str]] = {}
    for r in rows:
        pid = (r.get(id_col) or "").strip()
        if pid:
            out[pid] = r
    return out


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


def _row_date_interval(rec: dict) -> tuple[float, float] | None:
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


def write_bundle_outputs(
    bundle: dict,
    selected_set: set[str],
    selected_role: dict[str, str],
    panels_by_id: dict[str, set[str]],
    out_dir: Path,
) -> list[dict]:
    import numpy as np

    # Preserve parent bundle row order for deterministic output
    keep_idx: list[int] = []
    out_rows: list[dict[str, str]] = []
    for i, r in enumerate(bundle["rows"]):
        gid = r["genetic_id"]
        if gid not in selected_set:
            continue
        keep_idx.append(i)
        row_copy = dict(r)
        row_copy["cohort_role"] = selected_role[gid]
        if panels_by_id.get(gid) and "source_panels" not in row_copy:
            row_copy["source_panels"] = ",".join(sorted(panels_by_id[gid]))
        out_rows.append(row_copy)

    if not keep_idx:
        raise ValueError("Zero selected individuals are present in the genotype bundle")

    out_fields = list(bundle["fields"])
    if "cohort_role" not in out_fields:
        out_fields.append("cohort_role")
    if any("source_panels" in r for r in out_rows) and "source_panels" not in out_fields:
        out_fields.append("source_panels")

    sub_mat = np.ascontiguousarray(bundle["packed_mat"][np.asarray(keep_idx, dtype=np.int64)])
    gids_arr = np.array([r["genetic_id"] for r in out_rows], dtype="U")

    out_tsv = out_dir / "panel.tsv"
    out_snp = out_dir / "markers.snp"
    out_npz = out_dir / "panel.npz"

    _write_tsv(out_tsv, out_rows, out_fields)
    out_snp.write_bytes(bundle["snp_path"].read_bytes())
    np.savez(out_npz, genetic_id=gids_arr, packed_mat=sub_mat, snp_sha256=bundle["digests"]["markers.snp"])

    with out_snp.open("rb") as f:
        n_snps = sum(1 for ln in f if ln.strip())
    return [
        dict(kind="output", name="panel.tsv", count=str(len(out_rows)), sha256=file_sha256(out_tsv), note="bundle roster"),
        dict(kind="output", name="markers.snp", count=str(n_snps), sha256=file_sha256(out_snp), note="byte-identical parent map"),
        dict(kind="output", name="panel.npz", count=str(len(out_rows)), sha256=file_sha256(out_npz), note="2-bit packed_mat"),
    ]


def _eligible_graph_ids(people_records: list[dict], participant_ids: set[str]) -> set[str]:
    """Match genetic_network.lineages.evidence.eligible() exactly."""
    def _master(profile: dict) -> str | None:
        v = profile.get("master_id")
        if v is None or v in ("", "..", "NA", "unknown"):
            return None
        return str(v)

    identities = {p["id"]: _master(p) for p in people_records}
    counts = Counter(identities.values())
    return participant_ids | {
        p["id"]
        for p in people_records
        if not p.get("reserved", False) and (identities[p["id"]] is None or counts[identities[p["id"]]] == 1)
    }


def _materialize_lineages_and_projection(
    *,
    source_graph: dict,
    cohort_people: list[dict],
    cohort_participants: set[str],
    cohort_digest: str,
    lineages_path: Path,
    projection_path: Path | None,
    registry_dir: Path | None,
    sources_map: dict[str, tuple[Path, Path]] | None,
    out_dir: Path,
) -> list[dict]:
    """Filter or materialize standalone lineages.jsonl and optional projection.jsonl."""
    raw_lin = [decode_strict(ln) for ln in lineages_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if not raw_lin or not isinstance(raw_lin[0], dict):
        raise ValueError(f"Malformed lineages JSONL: {lineages_path}")
    l_hdr, *l_rows = raw_lin
    if l_hdr.get("kind") != "lineages" or l_hdr.get("schema") != 1:
        raise ValueError(f"Unknown lineage format in {lineages_path}")
    if l_hdr.get("release") != source_graph["digest"]:
        raise ValueError(
            f"Lineages release mismatch in {lineages_path}: {l_hdr.get('release')!r} != {source_graph['digest']!r}"
        )

    cohort_eligible = _eligible_graph_ids(cohort_people, cohort_participants)
    trees_by_key: dict[tuple[str, str, str], dict] = {}
    holds_by_pair: dict[tuple[str, str], dict] = {}
    obs_by_key: dict[str, dict] = {}
    obs_calls_by_key: dict[str, dict] = {}

    def _ingest_rows(rows_in: list[dict], id_map: dict[str, str] | None) -> None:
        for row in rows_in:
            k = row.get("kind")
            if k == "tree":
                tkey = (row["system"], row["tree"], row["version"])
                if tkey in trees_by_key and trees_by_key[tkey] != row:
                    raise ValueError(f"Conflicting lineage tree definition for {tkey}")
                trees_by_key[tkey] = row
            elif k == "hold":
                a_raw, b_raw = row["a"], row["b"]
                a = a_raw if id_map is None else id_map.get(a_raw)
                b = b_raw if id_map is None else id_map.get(b_raw)
                if a in cohort_eligible and b in cohort_eligible and a != b:
                    pk = (a, b) if a < b else (b, a)
                    holds_by_pair.setdefault(pk, dict(kind="hold", a=pk[0], b=pk[1], source=row["source"]))
            elif k == "observation":
                p_raw = row["person"]
                target_p = p_raw if id_map is None else id_map.get(p_raw)
                if target_p not in cohort_eligible:
                    continue
                obs_key = digest_obj([row["source_sha256"], row["id"]])
                mat = dict(row, person=target_p, flags=sorted(row["flags"]))
                call = dict(mat)
                call.pop("assay", None)
                call.pop("source", None)
                if obs_key in obs_calls_by_key:
                    if obs_calls_by_key[obs_key] != call:
                        raise ValueError(f"Conflicting reuse of lineage observation {obs_key}")
                    continue
                obs_calls_by_key[obs_key] = call
                obs_by_key[obs_key] = mat
            elif k == "mapping":
                continue
            else:
                raise ValueError(f"Unknown lineage record kind {k!r}")

    mappings = [r for r in l_rows if r.get("kind") == "mapping"]
    local = [r for r in l_rows if r.get("kind") != "mapping"]
    _ingest_rows(local, None)

    if mappings:
        for mp in sorted(mappings, key=lambda r: r["network"]):
            net = mp["network"]
            if mp.get("target_release") != source_graph["digest"]:
                raise ValueError(f"Mapping target_release mismatch for {net!r}")
            people_map: dict[str, str] = mp["people"]
            # Skip opening source panels that have zero people inside this cohort
            if not any(target in cohort_eligible for target in people_map.values()):
                continue
            src_panel_p: Path | None = None
            src_lin_p: Path | None = None
            if sources_map and net in sources_map:
                src_panel_p, src_lin_p = sources_map[net]
            elif registry_dir is not None:
                src_panel_p = registry_dir / f"{net}.jsonl"
                src_lin_p = registry_dir / "context" / net / "lineages.jsonl"
            if src_panel_p is None or src_lin_p is None or not src_panel_p.is_file() or not src_lin_p.is_file():
                raise FileNotFoundError(
                    f"Union lineage mapping for {net!r} needs --registry DIR or --lineage-source {net}=PANEL:LINEAGES"
                )
            src_panel = load_panel_jsonl(src_panel_p)
            if src_panel["digest"] != mp.get("source_release"):
                raise ValueError(
                    f"Source panel digest mismatch for {net!r}: {src_panel['digest']} != {mp.get('source_release')}"
                )
            src_lin = [decode_strict(ln) for ln in src_lin_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
            s_hdr, *s_rows = src_lin
            if s_hdr.get("release") != src_panel["digest"]:
                raise ValueError(f"Source lineage release mismatch in {src_lin_p}")
            _ingest_rows(s_rows, people_map)

    out_lin_records: list[dict] = [dict(kind="lineages", schema=1, release=cohort_digest)]
    for tkey in sorted(trees_by_key):
        out_lin_records.append(trees_by_key[tkey])
    for pk in sorted(holds_by_pair):
        out_lin_records.append(holds_by_pair[pk])
    for ok in sorted(obs_by_key):
        out_lin_records.append(obs_by_key[ok])

    out_lin_p = out_dir / "lineages.jsonl"
    out_lin_p.write_text("".join(encode_canonical(r) + "\n" for r in out_lin_records), encoding="utf-8")
    manifest_entries = [
        dict(
            kind="output",
            name="lineages.jsonl",
            count=str(len(obs_by_key)),
            sha256=file_sha256(out_lin_p),
            note=f"trees={len(trees_by_key)} holds={len(holds_by_pair)} observations={len(obs_by_key)}",
        )
    ]

    if projection_path is not None:
        raw_proj = [decode_strict(ln) for ln in projection_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if not raw_proj or not isinstance(raw_proj[0], dict):
            raise ValueError(f"Malformed projection JSONL: {projection_path}")
        p_hdr, *p_rows = raw_proj
        if p_hdr.get("kind") != "projection" or p_hdr.get("schema") != 1:
            raise ValueError(f"Unknown projection format in {projection_path}")
        if p_hdr.get("release") != source_graph["digest"]:
            raise ValueError(
                f"Projection release mismatch in {projection_path}: "
                f"{p_hdr.get('release')!r} != {source_graph['digest']!r}"
            )

        proj_trees: dict[tuple[str, str, str], dict] = {}
        proj_maps: dict[tuple[str, str, str], dict] = {}
        for row in p_rows:
            tkey = (row["system"], row["tree"], row["version"])
            if row.get("kind") == "tree":
                proj_trees[tkey] = row
            elif row.get("kind") == "project":
                proj_maps[tkey] = row
            else:
                raise ValueError(f"Unknown projection row kind {row.get('kind')!r}")

        kept_proj_rows: list[dict] = []
        n_proj_obs = 0
        n_proj_cw = 0
        for tkey in sorted(proj_maps):
            prow = proj_maps[tkey]
            new_obs = {k: v for k, v in prow["observations"].items() if k in obs_calls_by_key}
            new_cw: dict[str, str] = {}
            has_cw = "crosswalk" in prow
            if has_cw:
                new_cw = {k: v for k, v in prow["crosswalk"].items() if k in obs_calls_by_key}
            if not new_obs and not new_cw:
                continue

            out_prow = dict(
                kind="project",
                system=prow["system"],
                tree=prow["tree"],
                version=prow["version"],
                observations=new_obs,
            )
            if new_cw:
                out_prow["crosswalk"] = new_cw
                out_prow["crosswalk_source"] = prow["crosswalk_source"]
                out_prow["crosswalk_sha256"] = prow["crosswalk_sha256"]

            # Prune declared origins strictly to those actually used in surviving keys
            if "origins" in prow:
                used_origins = set()
                for k in (*new_obs.keys(), *new_cw.keys()):
                    call = obs_calls_by_key[k]
                    used_origins.add((call["method"], call["support"], call["tree"], call["version"]))
                pruned_origins = [
                    orig for orig in prow["origins"]
                    if (orig["method"], orig["support"], orig["tree"], orig["version"]) in used_origins
                ]
                out_prow["origins"] = pruned_origins

            kept_proj_rows.append(proj_trees[tkey])
            kept_proj_rows.append(out_prow)
            n_proj_obs += len(new_obs)
            n_proj_cw += len(new_cw)

        if kept_proj_rows:
            out_proj_hdr = dict(
                kind="projection",
                schema=1,
                release=cohort_digest,
                observations_sha256=digest_obj(obs_calls_by_key),
            )
            out_proj_p = out_dir / "projection.jsonl"
            out_proj_p.write_text(
                "".join(encode_canonical(r) + "\n" for r in [out_proj_hdr, *kept_proj_rows]),
                encoding="utf-8",
            )
            manifest_entries.append(
                dict(
                    kind="output",
                    name="projection.jsonl",
                    count=str(n_proj_obs + n_proj_cw),
                    sha256=file_sha256(out_proj_p),
                    note=f"projected_obs={n_proj_obs} crosswalked={n_proj_cw}",
                )
            )
        else:
            manifest_entries.append(
                dict(
                    kind="output",
                    name="projection.jsonl",
                    count="0",
                    sha256="",
                    note="omitted_no_projected_observations",
                )
            )

    return manifest_entries


def write_graph_outputs(
    *,
    graph: dict,
    spec: dict,
    spec_sha256: str,
    selected_set: set[str],
    selected_role: dict[str, str],
    pedigrees_records: list[dict] | None,
    lineages_path: Path | None,
    projection_path: Path | None,
    registry_dir: Path | None,
    sources_map: dict[str, tuple[Path, Path]] | None,
    out_dir: Path,
) -> list[dict]:
    g_cfg = spec.get("graph") or {}
    out_name = g_cfg.get("name") or f"{spec['name']} (cohort)"
    out_min_cm = _parse_decimal_str(g_cfg["min_cm"], "graph.min_cm") if g_cfg.get("min_cm") is not None else str(graph["header"]["min_cm"])
    min_cm_dec = Decimal(out_min_cm)
    inc_part = bool(g_cfg.get("include_participants", False))
    inc_all_part = bool(g_cfg.get("include_all_participants", False))
    inc_prop = bool(g_cfg.get("include_proposals", False))
    keep_tags = bool(g_cfg.get("keep_cross_map_tags", True))

    out_header: dict[str, object] = {
        "kind": "panel",
        "schema": 1,
        "name": out_name,
        "build": graph["header"]["build"],
        "min_cm": out_min_cm,
        "parent_release": graph["digest"],
        "cohort_name": spec["name"],
        "cohort_spec_sha256": spec_sha256,
    }
    if "protocol" in graph["header"]:
        out_header["parent_protocol"] = graph["header"]["protocol"]

    out_people: list[dict] = []
    kept_people_ids: set[str] = set()
    active_people_ids: set[str] = set()
    for p in graph["people"]:
        pid = p["id"]
        if pid not in selected_set:
            continue
        p_out = dict(p)
        if "networks" in p_out:
            p_out["source_networks"] = p_out.pop("networks")
        p_out["cohort_role"] = selected_role[pid]
        out_people.append(p_out)
        kept_people_ids.add(pid)
        if not p_out.get("reserved", False):
            active_people_ids.add(pid)

    if not out_people:
        raise ValueError("Zero selected individuals are present in the graph panel")

    out_entries: list[dict] = []
    out_participants: list[dict] = []
    kept_part_ids: set[str] = set()
    if inc_part or inc_all_part:
        for e in graph["entries"]:
            if e["origin"] in kept_people_ids:
                out_entries.append(dict(e))
                kept_part_ids.add(e["a"])
                kept_part_ids.add(e["b"])
        for pt in graph["participants"]:
            if inc_all_part or pt["id"] in kept_part_ids:
                out_participants.append(dict(pt))
                kept_part_ids.add(pt["id"])

    out_links: list[dict] = []
    for lk in graph["links"]:
        if lk["a"] in kept_people_ids and lk["b"] in kept_people_ids:
            span = lk["span"]
            if Decimal(str(span[4])) - Decimal(str(span[3])) < min_cm_dec:
                continue
            lk_out = dict(lk)
            if not keep_tags:
                lk_out.pop("network", None)
            out_links.append(lk_out)

    out_proposals: list[dict] = []
    if inc_prop:
        for pr in graph["proposals"]:
            if pr["origin"] in kept_people_ids and pr["target"] in kept_people_ids:
                out_proposals.append(dict(pr))

    panel_records = [out_header, *out_people, *out_participants, *out_entries, *out_links, *out_proposals]
    cohort_digest = _canonical_panel_digest(panel_records)

    out_panel_p = out_dir / "panel.jsonl"
    out_panel_p.write_text("".join(encode_canonical(r) + "\n" for r in panel_records), encoding="utf-8")
    manifest_entries = [
        dict(
            kind="output",
            name="panel.jsonl",
            count=str(len(out_people)),
            sha256=cohort_digest,
            note=f"links={len(out_links)} participants={len(out_participants)} entries={len(out_entries)} proposals={len(out_proposals)}",
        )
    ]

    if pedigrees_records is not None:
        out_ped: list[dict] = []
        n_births = 0
        n_arms = 0
        n_holds = 0
        for r in pedigrees_records:
            k = r.get("kind")
            if k == "birth":
                if r["person"] in active_people_ids:
                    out_ped.append(dict(r, release=cohort_digest))
                    n_births += 1
            elif k == "arm":
                if r["a"] in active_people_ids and r["b"] in active_people_ids:
                    out_ped.append(dict(r, release=cohort_digest))
                    n_arms += 1
                    if r.get("evidence") == "hold":
                        n_holds += 1
        out_ped_p = out_dir / "pedigrees.jsonl"
        out_ped_p.write_text("".join(encode_canonical(r) + "\n" for r in out_ped), encoding="utf-8")
        manifest_entries.append(
            dict(
                kind="output",
                name="pedigrees.jsonl",
                count=str(len(out_ped)),
                sha256=file_sha256(out_ped_p),
                note=f"births={n_births} arms={n_arms} holds={n_holds}",
            )
        )

    if lineages_path is not None:
        manifest_entries.extend(
            _materialize_lineages_and_projection(
                source_graph=graph,
                cohort_people=out_people,
                cohort_participants=kept_part_ids,
                cohort_digest=cohort_digest,
                lineages_path=lineages_path,
                projection_path=projection_path,
                registry_dir=registry_dir,
                sources_map=sources_map,
                out_dir=out_dir,
            )
        )

    return manifest_entries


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
