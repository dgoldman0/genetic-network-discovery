"""Write the selected bundles, graphs and release-bound companion files."""
from __future__ import annotations

from collections import Counter
from decimal import Decimal
from pathlib import Path

from .cohort_inputs import (
    _canonical_panel_digest, _parse_decimal_str, _write_tsv, decode_strict, digest_obj,
    encode_canonical, file_sha256, load_panel_jsonl,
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
