"""Compare selected lineage names on another reference without changing the reported calls."""
import re

from ..model import encode, label, require
from .evidence import Tree, digest, fields, tree_key

CROSSWALK_FIELDS = ("crosswalk", "crosswalk_source", "crosswalk_sha256")


def projection_header(panel, evidence):
    """Bind the review to a panel and the complete set of reconciled source observations."""
    return dict(kind="projection", schema=1, release=panel.digest,
                observations_sha256=digest(evidence.observations))


def _declared_origins(system, target_key, evidence, raw):
    require(isinstance(raw, list) and raw, "Expected nonempty projection origins")
    allowed = set()
    for item in raw:
        fields(item, "method support tree version")
        method, support = item["method"], item["support"]
        require(method in ("archive", "markers") and support in ("reported", "supported"),
                "Invalid projection origin method or support")
        tree_name, version = item["tree"], item["version"]
        if tree_name is not None or version is not None:
            origin_tree = tree_key(dict(system=system, tree=tree_name, version=version))
        else:
            origin_tree = (system, None, None)
        require(origin_tree != target_key and origin_tree not in evidence.trees,
                "Preserve the source tree")
        entry = (method, support, tree_name, version)
        require(entry not in allowed, "Repeated projection origin")
        allowed.add(entry)
    return allowed


def _validate_crosswalk_meta(row):
    present = [name for name in CROSSWALK_FIELDS if name in row]
    if not present:
        return None
    require(len(present) == len(CROSSWALK_FIELDS),
            "Crosswalk requires crosswalk, crosswalk_source and crosswalk_sha256 together")
    cw = row["crosswalk"]
    require(isinstance(cw, dict) and cw, "Expected nonempty crosswalk mapping")
    src = label(row["crosswalk_source"])
    sha = label(row["crosswalk_sha256"])
    require(re.fullmatch("[0-9a-f]{64}", sha), "Invalid crosswalk source digest")
    return cw, src, sha


def project(panel, evidence, records):
    """Validate an explicit exact-name and optional audited crosswalk projection view."""
    header, *rows = records
    require(isinstance(header, dict) and type(header.get("schema")) is int and
            header == projection_header(panel, evidence), "Different projection release or observations")
    require(rows and all(isinstance(r, dict) for r in rows), "Expected projection rows")
    trees, mappings, crosswalks, declared = {}, {}, {}, {}
    projected, crosswalked, crosswalk_rows = {}, {}, {}
    for row in rows:
        if row.get("kind") == "tree":
            tree = Tree(row)
            require(tree.key not in trees and tree.key not in evidence.trees and not tree.aliases,
                    "Repeated projection tree or unsupported aliases")
            trees[tree.key] = tree
        else:
            fields(row, "kind system tree version observations", ("origins", *CROSSWALK_FIELDS))
            key = tree_key(row)
            cw_meta = _validate_crosswalk_meta(row)
            obs_map = row["observations"]
            require(row["kind"] == "project" and key not in mappings and isinstance(obs_map, dict)
                    and (bool(obs_map) or cw_meta is not None),
                    "Expected one nonempty mapping per projection tree")
            if cw_meta is not None:
                require(set(obs_map).isdisjoint(cw_meta[0]),
                        "Projection observation cannot appear in both observations and crosswalk")
                crosswalks[key] = (cw_meta[0], cw_meta[1], cw_meta[2], row)
            mappings[key] = obs_map
            if "origins" in row:
                declared[key] = _declared_origins(key[0], key, evidence, row["origins"])
    require(trees.keys() == mappings.keys(), "Missing projection tree or mapping")
    for key, names in mappings.items():
        system, name, version = key
        allowed = declared.get(key)
        originals, used_origins = set(), set()

        def check_origin(call):
            original = system, call["tree"], call["version"]
            require(original != key and original not in evidence.trees, "Preserve the source tree")
            if allowed is None:
                require(call["method"] == "archive" and call["support"] == "reported",
                        "Missing, repeated or ineligible projection observation")
                originals.add(original)
            else:
                origin = (call["method"], call["support"], call["tree"], call["version"])
                require(origin in allowed, "Undeclared projection origin")
                used_origins.add(origin)

        for k, branch in names.items():
            call = evidence.observations.get(k)
            require(call is not None and k not in projected and call["system"] == system and
                    not call["flags"] and branch == call["branch"] and branch in trees[key].parents,
                    "Missing, repeated or ineligible projection observation")
            check_origin(call)
            projected[k] = dict(call, tree=name, version=version)

        if key in crosswalks:
            cw_map, cw_src, cw_sha, cw_row = crosswalks[key]
            for k, target_branch in cw_map.items():
                call = evidence.observations.get(k)
                require(call is not None and k not in projected and call["system"] == system and
                        not call["flags"] and call["branch"] is not None and call["support"] != "uncertain" and
                        isinstance(target_branch, str) and label(target_branch) in trees[key].parents and
                        target_branch != call["branch"],
                        "Missing, repeated or ineligible crosswalk observation")
                check_origin(call)
                projected[k] = dict(call, tree=name, version=version, branch=target_branch)
                crosswalked[k] = dict(source=cw_src, source_sha256=cw_sha)
            crosswalk_rows[key] = dict(
                kind="crosswalk", system=system, tree=name, version=version,
                source=cw_src, source_sha256=cw_sha, record_sha256=digest(cw_row),
            )

        if allowed is None:
            require(len(originals) == 1, "Cannot combine different source tree versions")
        else:
            require(used_origins == allowed, "Unused projection origin")
    # Add only validated, labelled reference definitions. Source observations remain intact.
    for row in rows:
        if row["kind"] == "tree":
            key = tree_key(row)
            evidence.tree_rows[key] = row
    evidence.projected = projected
    evidence.projection_trees = trees
    evidence.crosswalked = crosswalked
    evidence.crosswalk_rows = crosswalk_rows
    return digest([header, *sorted(rows, key=encode)])
