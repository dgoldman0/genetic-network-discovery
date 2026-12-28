"""Validate cohort specifications and load source bundles, graphs and metadata."""
from __future__ import annotations

from collections import defaultdict
import csv
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
import math
from pathlib import Path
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
    from adaptive_kinship.bundle import read_bundle

    data = read_bundle(bundle_dir)
    rows, fields, pmat, digests = data.rows, data.fields, data.packed, data.digests
    gids = [row["genetic_id"] for row in rows]
    snp_p = bundle_dir / "markers.snp"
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
