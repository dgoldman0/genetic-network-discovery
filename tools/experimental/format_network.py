#!/usr/bin/env python3
"""Experimental curated-table schema: 1 network serializer and ancIBD screen formatter.

Keeps human review strictly separate from publication per SCOPE.md:
  - Subcommand `panel`: serializes explicitly study-curated TSV tables (people,
    reviewed measured links with provenance refs, births, arms, and identity
    holds) into canonical schema: 1 `panel.jsonl` and optional `evidence.jsonl`,
    verifying digest bindings and failing closed if any link crosses a hold or
    reserved person. Never auto-promotes unreviewed screening tables.
  - Subcommand `ancibd-screens`: formats reviewed ancIBD segment TSVs onto an
    existing panel's canonical release digest and genome build as read-only
    `genetic-network-loci --screens` JSONL rows (`basis=screen`), preserving
    the boundary between candidate screens and published panel links.

Requires only Python 3.10+ standard library.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
from pathlib import Path
import re


VALID_ARM_EVIDENCE = frozenset({"hold", "lead", "screen_segment", "recorded", "parent_child"})
VALID_SEX = frozenset({"M", "F", "?"})
MISSING_TOKENS = frozenset({"", "na", "n/a", "..", "none", "null", "-"})


def encode_canonical(obj: object) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        if not rd.fieldnames:
            raise ValueError(f"Empty or headerless TSV: {path}")
        return list(rd.fieldnames), list(rd)


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _req_label(value: str, what: str) -> str:
    if not isinstance(value, str) or not value.strip() or not value.isprintable():
        raise ValueError(f"Invalid {what}: {value!r}")
    return value.strip()


def _parse_bool(raw: str | None, default: bool, what: str) -> bool:
    if raw is None or not raw.strip():
        return default
    low = raw.strip().lower()
    if low in ("1", "true", "yes", "y"):
        return True
    if low in ("0", "false", "no", "n"):
        return False
    raise ValueError(f"Invalid boolean for {what}: {raw!r}")


def _parse_decimal_str(raw: str, what: str) -> str:
    try:
        d = Decimal(str(raw).strip())
    except InvalidOperation as e:
        raise ValueError(f"Invalid decimal for {what}: {raw!r}") from e
    if not d.is_finite():
        raise ValueError(f"Non-finite decimal for {what}: {raw!r}")
    # Normalize trailing zeros cleanly without scientific notation
    norm = format(d.normalize(), "f")
    if "." in norm:
        norm = norm.rstrip("0").rstrip(".")
    return norm if norm else "0"


def _parse_number_json(raw: str, what: str) -> int | float:
    s = raw.strip()
    try:
        d = Decimal(s)
    except InvalidOperation as e:
        raise ValueError(f"Invalid number for {what}: {raw!r}") from e
    if not d.is_finite():
        raise ValueError(f"Non-finite number for {what}: {raw!r}")
    if d == d.to_integral_value():
        return int(d)
    return float(d)


def _parse_sex(raw: str | None) -> str:
    if raw is None:
        return "?"
    s = raw.strip().upper()
    if s in ("M", "MALE", "XY"):
        return "M"
    if s in ("F", "FEMALE", "XX"):
        return "F"
    if s in ("", "?", "U", "NA", "N/A", "..", "UNKNOWN"):
        return "?"
    raise ValueError(f"Unrecognized sex value: {raw!r}")


def _validate_span(chrom: int, start_bp: int, end_bp: int, start_cm_s: str, end_cm_s: str) -> list:
    if chrom <= 0 or not (0 < start_bp < end_bp):
        raise ValueError(f"Invalid physical span: chr{chrom}:{start_bp}-{end_bp}")
    lo = Decimal(start_cm_s)
    hi = Decimal(end_cm_s)
    if not (Decimal(0) <= lo < hi):
        raise ValueError(f"Invalid genetic span: chr{chrom}:{start_cm_s}-{end_cm_s}")
    return [chrom, start_bp, end_bp, start_cm_s, end_cm_s]


def _canonical_panel_digest(records: list[dict]) -> str:
    payload = "".join(encode_canonical(r) + "\n" for r in records)
    return sha256(payload.encode("utf-8")).hexdigest()


def cmd_panel(args: argparse.Namespace) -> int:
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError(f"Output directory {args.out} already exists and is non-empty")

    header: dict[str, object] = {
        "kind": "panel",
        "schema": 1,
        "name": _req_label(args.name, "panel name"),
        "build": _req_label(args.build, "genome build"),
        "min_cm": _parse_decimal_str(args.min_cm, "min_cm"),
    }
    if Decimal(str(header["min_cm"])) <= 0:
        raise ValueError("--min-cm must be positive")
    for spec in args.header_meta:
        if "=" not in spec:
            raise ValueError(f"Invalid --header-meta {spec!r}; expected KEY=VAL")
        k, v = spec.split("=", 1)
        k = _req_label(k, "header metadata key")
        if k in header:
            raise ValueError(f"Cannot override core panel header field {k!r}")
        header[k] = _req_label(v, f"header metadata {k}")

    p_fields, p_rows = read_tsv(args.people)
    req_p = {"id", "date", "mean_ce", "assay", "review"}
    if not req_p <= set(p_fields):
        raise ValueError(f"{args.people} must contain columns: {sorted(req_p)}")
    if not p_rows:
        raise ValueError(f"No rows in {args.people}")

    core_p = {"id", "date", "mean_ce", "assay", "review", "root", "reserved"}
    extra_cols = [c for c in p_fields if c not in core_p]

    person_records: list[dict] = []
    people_ids: set[str] = set()
    reserved_ids: set[str] = set()
    for row in p_rows:
        pid = _req_label(row["id"], "person id")
        if pid in people_ids:
            raise ValueError(f"Duplicate person id in {args.people}: {pid}")
        people_ids.add(pid)
        root_flag = _parse_bool(row.get("root"), True, f"{pid}.root")
        res_flag = _parse_bool(row.get("reserved"), False, f"{pid}.reserved")
        if root_flag and res_flag:
            raise ValueError(f"Person {pid} cannot be both root=true and reserved=true")
        if res_flag:
            reserved_ids.add(pid)
        rec: dict[str, object] = {
            "kind": "person",
            "id": pid,
            "date": _req_label(row["date"], f"{pid}.date"),
            "mean_ce": _parse_number_json(row["mean_ce"], f"{pid}.mean_ce"),
            "assay": _req_label(row["assay"], f"{pid}.assay"),
            "review": _req_label(row["review"], f"{pid}.review"),
            "root": root_flag,
            "reserved": res_flag,
        }
        for col in extra_cols:
            val = (row.get(col) or "").strip()
            if val:
                rec[col] = val
        person_records.append(rec)
    if not args.preserve_order:
        person_records.sort(key=lambda r: str(r["id"]))

    # Pre-load holds and arms to enforce fail-closed check that no link crosses a hold
    held_pairs: set[tuple[str, str]] = set()
    arm_by_pair: dict[tuple[str, str], dict] = {}
    if args.arms:
        a_fields, a_rows = read_tsv(args.arms)
        if not {"a", "b", "evidence", "source"} <= set(a_fields):
            raise ValueError(f"{args.arms} must contain columns: a, b, evidence, source")
        for row in a_rows:
            a = _req_label(row["a"], "arm.a")
            b = _req_label(row["b"], "arm.b")
            if a == b or a not in people_ids or b not in people_ids:
                raise ValueError(f"Arm references unknown or repeated person: {a}, {b}")
            if a in reserved_ids or b in reserved_ids:
                raise ValueError(f"Arm references reserved person: {a}, {b}")
            ev = _req_label(row["evidence"], "arm.evidence")
            if ev not in VALID_ARM_EVIDENCE:
                raise ValueError(f"Invalid arm evidence {ev!r} for ({a}, {b})")
            pk = (a, b) if a < b else (b, a)
            if pk in arm_by_pair:
                raise ValueError(f"Duplicate arm for unordered pair {pk}")
            parent = (row.get("parent") or "unknown").strip() or "unknown"
            if parent != "unknown" and not (ev == "parent_child" and parent in pk):
                raise ValueError(f"Invalid arm parent {parent!r} for {pk} (evidence={ev})")
            m_raw = (row.get("markers") or "").strip()
            markers = None if m_raw.lower() in MISSING_TOKENS else int(m_raw)
            if markers is not None and markers < 0:
                raise ValueError(f"Negative marker count for {pk}: {markers}")
            d_raw = (row.get("detection") or "").strip()
            detection = None if d_raw.lower() in MISSING_TOKENS else float(d_raw)
            if detection is not None and not (0.0 <= detection <= 1.0):
                raise ValueError(f"Detection probability out of [0, 1] for {pk}: {detection}")
            copy_val = _req_label((row.get("copy") or "unknown").strip() or "unknown", "arm.copy")
            src = _req_label(row["source"], "arm.source")
            arm_by_pair[pk] = dict(
                kind="arm", a=pk[0], b=pk[1], evidence=ev, markers=markers,
                detection=detection, copy=copy_val, parent=parent, source=src,
            )
            if ev == "hold":
                held_pairs.add(pk)

    if args.holds:
        h_fields, h_rows = read_tsv(args.holds)
        if not {"a", "b"} <= set(h_fields):
            raise ValueError(f"{args.holds} must contain columns: a, b")
        for row in h_rows:
            a = _req_label(row["a"], "hold.a")
            b = _req_label(row["b"], "hold.b")
            if a == b or a not in people_ids or b not in people_ids:
                raise ValueError(f"Hold references unknown or repeated person: {a}, {b}")
            if a in reserved_ids or b in reserved_ids:
                raise ValueError(f"Hold references reserved person: {a}, {b}")
            pk = (a, b) if a < b else (b, a)
            held_pairs.add(pk)
            if pk in arm_by_pair:
                if arm_by_pair[pk]["evidence"] != "hold":
                    raise ValueError(f"Pair {pk} is in --holds but has non-hold evidence in --arms")
                continue
            src = (row.get("source") or "").strip() or args.hold_source
            arm_by_pair[pk] = dict(
                kind="arm", a=pk[0], b=pk[1], evidence="hold", markers=None,
                detection=None, copy="unknown", parent="unknown", source=_req_label(src, "hold.source"),
            )

    link_records: list[dict] = []
    seen_links: set[tuple] = set()
    if args.links:
        l_fields, l_rows = read_tsv(args.links)
        req_l = {"a", "b", "chrom", "start_bp", "end_bp", "start_cm", "end_cm", "ref"}
        if not req_l <= set(l_fields):
            raise ValueError(f"{args.links} must contain columns: {sorted(req_l)}")
        for row in l_rows:
            a = _req_label(row["a"], "link.a")
            b = _req_label(row["b"], "link.b")
            if a == b or a not in people_ids or b not in people_ids:
                raise ValueError(f"Link references unknown or repeated person: {a}, {b}")
            if a in reserved_ids or b in reserved_ids:
                raise ValueError(f"Link references reserved person: {a}, {b}")
            pk = (a, b) if a < b else (b, a)
            if pk in held_pairs:
                raise ValueError(f"Refusing to emit measured link on identity-held pair {pk}")
            span = _validate_span(
                int(row["chrom"]), int(row["start_bp"]), int(row["end_bp"]),
                _parse_decimal_str(row["start_cm"], "link.start_cm"),
                _parse_decimal_str(row["end_cm"], "link.end_cm"),
            )
            lk_key = (pk[0], pk[1], tuple(span))
            if lk_key in seen_links:
                raise ValueError(f"Duplicate measured link for {pk} span={span}")
            seen_links.add(lk_key)
            rec: dict[str, object] = {
                "kind": "link",
                "a": pk[0],
                "b": pk[1],
                "span": span,
                "ref": _req_label(row["ref"], "link.ref"),
            }
            net = (row.get("network") or "").strip()
            if net:
                rec["network"] = net
            link_records.append(rec)
        link_records.sort(key=lambda r: (str(r["a"]), str(r["b"]), int(r["span"][0]), int(r["span"][1]), int(r["span"][2])))

    panel_records = [header, *person_records, *link_records]
    release_digest = _canonical_panel_digest(panel_records)

    evidence_records: list[dict] = []
    seen_births: set[str] = set()
    if args.births:
        b_fields, b_rows = read_tsv(args.births)
        if not {"person", "early", "late", "source"} <= set(b_fields):
            raise ValueError(f"{args.births} must contain columns: person, early, late, source")
        for row in b_rows:
            who = _req_label(row["person"], "birth.person")
            if who not in people_ids or who in reserved_ids:
                raise ValueError(f"Birth record references unknown or reserved person: {who}")
            if who in seen_births:
                raise ValueError(f"Duplicate birth record for person: {who}")
            seen_births.add(who)
            early, late = int(row["early"]), int(row["late"])
            if early > late:
                raise ValueError(f"Invalid birth bounds for {who}: {early} > {late}")
            sex = _parse_sex(row.get("sex"))
            evidence_records.append(dict(
                kind="birth", release=release_digest, person=who,
                early=early, late=late, sex=sex,
                source=_req_label(row["source"], "birth.source"),
            ))
        evidence_records.sort(key=lambda r: str(r["person"]))

    for pk in sorted(arm_by_pair):
        evidence_records.append(dict(arm_by_pair[pk], release=release_digest))

    # Optional live validation against genetic_network if importable
    validated_with_core = 0
    try:
        from genetic_network.model import Panel
        from genetic_network.pedigrees.search import Layer
        p_obj = Panel(panel_records)
        if p_obj.digest != release_digest:
            raise AssertionError("Internal digest mismatch with genetic_network.model.Panel")
        if evidence_records:
            Layer(p_obj, evidence_records)
        validated_with_core = 1
    except ImportError:
        pass

    args.out.mkdir(parents=True, exist_ok=True)
    panel_p = args.out / "panel.jsonl"
    panel_p.write_text("".join(encode_canonical(r) + "\n" for r in panel_records), encoding="utf-8")

    ev_sha = "none"
    if evidence_records:
        ev_p = args.out / "evidence.jsonl"
        ev_p.write_text("".join(encode_canonical(r) + "\n" for r in evidence_records), encoding="utf-8")
        ev_sha = file_sha256(ev_p)

    manifest = [
        dict(key="release_digest", value=release_digest),
        dict(key="panel.jsonl_sha256", value=file_sha256(panel_p)),
        dict(key="evidence.jsonl_sha256", value=ev_sha),
        dict(key="people", value=str(len(person_records))),
        dict(key="reserved", value=str(len(reserved_ids))),
        dict(key="links", value=str(len(link_records))),
        dict(key="births", value=str(len(seen_births))),
        dict(key="arms", value=str(len(arm_by_pair))),
        dict(key="holds", value=str(len(held_pairs))),
        dict(key="validated_with_genetic_network", value=str(validated_with_core)),
        dict(key="input_people_sha256", value=file_sha256(args.people)),
    ]
    for name, path in (("links", args.links), ("births", args.births), ("arms", args.arms), ("holds", args.holds)):
        if path is not None:
            manifest.append(dict(key=f"input_{name}_sha256", value=file_sha256(path)))
    write_tsv(args.out / "network_manifest.tsv", manifest, ["key", "value"])
    return 0


def _read_panel_index(panel_path: Path) -> tuple[str, str, set[str], dict[str, str]]:
    """Read release digest, build, eligible non-reserved person IDs, and unique master_id -> id map."""
    lines = panel_path.read_text(encoding="utf-8").splitlines()
    records = [json.loads(line) for line in lines if line.strip()]
    if not records or records[0].get("kind") != "panel" or records[0].get("schema") != 1:
        raise ValueError(f"Expected schema: 1 panel.jsonl at {panel_path}")
    digest = _canonical_panel_digest(records)
    build = _req_label(str(records[0]["build"]), "panel build")
    eligible: set[str] = set()
    master_counts: dict[str, list[str]] = {}
    for r in records[1:]:
        if r.get("kind") == "person" and not r.get("reserved", False):
            pid = str(r["id"])
            eligible.add(pid)
            mid = r.get("master_id")
            if isinstance(mid, str) and mid.strip():
                master_counts.setdefault(mid.strip(), []).append(pid)
    unique_master = {m: ids[0] for m, ids in master_counts.items() if len(ids) == 1}
    return digest, build, eligible, unique_master


def _pick_col(cols: set[str], *candidates: str) -> str | None:
    for c in candidates:
        if c in cols:
            return c
    return None


def cmd_ancibd_screens(args: argparse.Namespace) -> int:
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError(f"Output directory {args.out} already exists and is non-empty")

    release_digest, build, eligible, unique_master = _read_panel_index(args.panel)
    source = _req_label(args.source, "source")

    id_map: dict[str, str] = {}
    if args.id_map:
        m_fields, m_rows = read_tsv(args.id_map)
        c_src = _pick_col(set(m_fields), "ancibd_id", "source_id", "from")
        c_dst = _pick_col(set(m_fields), "panel_id", "id", "to")
        if not c_src or not c_dst:
            raise ValueError(f"{args.id_map} must contain (ancibd_id, panel_id) or (source_id, id) columns")
        for r in m_rows:
            id_map[r[c_src].strip()] = r[c_dst].strip()

    allowed_states = {s.strip().upper() for s in args.states.split(",") if s.strip()} if args.states else None

    def resolve_id(raw_id: str) -> str | None:
        rid = raw_id.strip()
        if rid in id_map:
            mapped = id_map[rid]
            return mapped if mapped in eligible else None
        if rid in eligible:
            return rid
        if args.match_master_id and rid in unique_master:
            return unique_master[rid]
        return None

    screen_rows: list[dict] = []
    seen_keys: set[tuple] = set()
    skipped_unknown = 0
    skipped_filter = 0
    skipped_dup = 0
    input_hashes: list[tuple[str, str]] = []

    for tsv_path in args.ancibd:
        input_hashes.append((tsv_path.name, file_sha256(tsv_path)))
        fields, rows = read_tsv(tsv_path)
        cols = set(fields)
        c_id1 = _pick_col(cols, "iid1", "a", "id1")
        c_id2 = _pick_col(cols, "iid2", "b", "id2")
        c_pair = _pick_col(cols, "pair")
        if not ((c_id1 and c_id2) or c_pair):
            raise ValueError(f"{tsv_path}: expected (iid1, iid2) or pair column")
        c_chr = _pick_col(cols, "ch", "chrom", "chr")
        c_sbp = _pick_col(cols, "StartBP", "start_bp", "Start_BP")
        c_ebp = _pick_col(cols, "EndBP", "end_bp", "End_BP")
        c_scm = _pick_col(cols, "StartCM", "start_cm", "Start_cM")
        c_ecm = _pick_col(cols, "EndCM", "end_cm", "End_cM")
        c_sm = _pick_col(cols, "StartM", "start_m", "Start")
        c_em = _pick_col(cols, "EndM", "end_m", "End")
        if not (c_chr and c_sbp and c_ebp and ((c_scm and c_ecm) or (c_sm and c_em))):
            raise ValueError(f"{tsv_path}: missing required chrom/BP/cM-or-M columns")
        c_nsnp = _pick_col(cols, "n_snp", "n_snps", "length", "n_markers")
        c_state = _pick_col(cols, "state", "ibd_state")
        c_engine = _pick_col(cols, "engine")

        ref_prefix = args.ref_prefix or tsv_path.stem
        for row_i, r in enumerate(rows, 1):
            if c_state and allowed_states is not None:
                st_val = r[c_state].strip().upper()
                if st_val and st_val not in allowed_states:
                    skipped_filter += 1
                    continue
            if c_engine and args.engine_filter:
                if r[c_engine].strip() != args.engine_filter:
                    skipped_filter += 1
                    continue
            if c_id1 and c_id2:
                raw_a, raw_b = r[c_id1], r[c_id2]
            else:
                parts = re.split(r"\s*[x×]\s*", r[c_pair].strip(), maxsplit=1)
                if len(parts) != 2:
                    raise ValueError(f"{tsv_path}:{row_i}: cannot parse pair column {r[c_pair]!r}")
                raw_a, raw_b = parts

            pa = resolve_id(raw_a)
            pb = resolve_id(raw_b)
            if pa is None or pb is None or pa == pb:
                if args.on_unknown == "error":
                    raise ValueError(f"{tsv_path}:{row_i}: unresolved or self pair ({raw_a!r}, {raw_b!r})")
                skipped_unknown += 1
                continue

            chrom = int(r[c_chr])
            start_bp = int(float(r[c_sbp]))
            end_bp = int(float(r[c_ebp]))
            if c_scm and c_ecm:
                lo_cm = Decimal(r[c_scm].strip())
                hi_cm = Decimal(r[c_ecm].strip())
            else:
                # Native ancIBD StartM/EndM are in Morgans -> convert to cM
                lo_raw = Decimal(r[c_sm].strip())
                hi_raw = Decimal(r[c_em].strip())
                scale = Decimal(100) if hi_raw <= Decimal(10) else Decimal(1)
                lo_cm = lo_raw * scale
                hi_cm = hi_raw * scale

            len_cm = hi_cm - lo_cm
            if len_cm < Decimal(str(args.min_cm)):
                skipped_filter += 1
                continue

            if c_nsnp and r[c_nsnp].strip().lower() not in MISSING_TOKENS:
                n_snps = int(float(r[c_nsnp]))
                if n_snps < args.min_snps:
                    skipped_filter += 1
                    continue
                if args.min_snp_density > 0 and float(len_cm) > 0:
                    if (n_snps / float(len_cm)) < args.min_snp_density:
                        skipped_filter += 1
                        continue

            a, b = (pa, pb) if pa < pb else (pb, pa)
            span = _validate_span(
                chrom, start_bp, end_bp,
                _parse_decimal_str(str(lo_cm), "start_cm"),
                _parse_decimal_str(str(hi_cm), "end_cm"),
            )
            key = (source, a, b, tuple(span))
            if key in seen_keys:
                skipped_dup += 1
                continue
            seen_keys.add(key)
            screen_rows.append(dict(
                release=release_digest,
                build=build,
                source=source,
                a=a,
                b=b,
                span=span,
                ref=f"{ref_prefix}:row{row_i}",
            ))

    screen_rows.sort(key=lambda r: (r["a"], r["b"], r["span"][0], r["span"][1], r["span"][2]))

    args.out.mkdir(parents=True, exist_ok=True)
    out_jsonl = args.out / "screens.jsonl"
    out_jsonl.write_text("".join(encode_canonical(r) + "\n" for r in screen_rows), encoding="utf-8")

    manifest = [
        dict(key="panel_release_digest", value=release_digest),
        dict(key="panel_build", value=build),
        dict(key="source", value=source),
        dict(key="screens.jsonl_sha256", value=file_sha256(out_jsonl)),
        dict(key="screens_emitted", value=str(len(screen_rows))),
        dict(key="skipped_unknown_or_self", value=str(skipped_unknown)),
        dict(key="skipped_filter", value=str(skipped_filter)),
        dict(key="skipped_duplicate_span", value=str(skipped_dup)),
        dict(key="min_cm", value=str(args.min_cm)),
        dict(key="min_snps", value=str(args.min_snps)),
        dict(key="min_snp_density", value=str(args.min_snp_density)),
    ]
    for name, h in input_hashes:
        manifest.append(dict(key=f"input_{name}_sha256", value=h))
    write_tsv(args.out / "ancibd_screens_manifest.tsv", manifest, ["key", "value"])
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_panel = sub.add_parser("panel", help="Serialize curated TSVs into schema: 1 panel.jsonl + evidence.jsonl")
    p_panel.add_argument("--name", required=True, help="Panel display name")
    p_panel.add_argument("--build", default="GRCh37", help="Genome build (default: GRCh37)")
    p_panel.add_argument("--min-cm", default="4", help="Panel minimum overlap in cM (default: 4)")
    p_panel.add_argument("--header-meta", action="append", default=[], metavar="KEY=VAL",
                         help="Optional extra provenance metadata on the panel header row")
    p_panel.add_argument("--people", type=Path, required=True, help="Curated people TSV")
    p_panel.add_argument("--links", type=Path, help="Curated reviewed measured links TSV")
    p_panel.add_argument("--births", type=Path, help="Curated birth bounds TSV for evidence.jsonl")
    p_panel.add_argument("--arms", type=Path, help="Curated pedigree arms TSV for evidence.jsonl")
    p_panel.add_argument("--holds", type=Path, help="Optional curated identity holds TSV (a, b[, source])")
    p_panel.add_argument("--hold-source", default="Reviewed identity hold",
                         help="Default source text for --holds rows without a source column")
    p_panel.add_argument("--preserve-order", action="store_true",
                         help="Preserve people TSV row order instead of sorting lexically by id")
    p_panel.add_argument("--out", type=Path, required=True, help="Fresh output directory")

    p_anc = sub.add_parser("ancibd-screens",
                           help="Format reviewed ancIBD TSVs into genetic-network-loci --screens JSONL")
    p_anc.add_argument("--panel", type=Path, required=True, help="Target schema: 1 panel.jsonl")
    p_anc.add_argument("--ancibd", type=Path, action="append", required=True,
                       help="Input ancIBD TSV file (repeatable)")
    p_anc.add_argument("--source", required=True, help="Distinct screen source label (e.g. ancIBD_v0.8)")
    p_anc.add_argument("--id-map", type=Path, help="Optional TSV mapping ancibd_id -> panel_id")
    p_anc.add_argument("--match-master-id", action="store_true",
                       help="Fall back to unique person.master_id matches when ancIBD ID omits assay suffix")
    p_anc.add_argument("--min-cm", type=float, default=8.0, help="Min tract length in cM (default: 8.0)")
    p_anc.add_argument("--min-snps", type=int, default=0, help="Min SNPs per tract when column exists (default: 0)")
    p_anc.add_argument("--min-snp-density", type=float, default=0.0,
                       help="Min SNPs/cM when n_snps column exists (e.g. 220; default: 0)")
    p_anc.add_argument("--states", default="IBD1,IBD2",
                       help="Comma-separated allowed state values when state column exists (default: IBD1,IBD2)")
    p_anc.add_argument("--engine-filter", help="Optional exact engine filter when engine column exists")
    p_anc.add_argument("--ref-prefix", help="Prefix for screen ref strings (default: input filename stem)")
    p_anc.add_argument("--on-unknown", choices=("error", "skip"), default="error",
                       help="How to handle IDs absent from the target panel (default: error)")
    p_anc.add_argument("--out", type=Path, required=True, help="Fresh output directory")

    args = ap.parse_args(argv)
    if args.cmd == "panel":
        return cmd_panel(args)
    return cmd_ancibd_screens(args)


if __name__ == "__main__":
    raise SystemExit(main())
