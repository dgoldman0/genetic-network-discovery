"""Compare selected lineage names on another reference without changing the reported calls."""
from ..model import encode, require
from .evidence import Tree, digest, fields, tree_key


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


def project(panel, evidence, records):
    """Validate an explicit exact-name crosswalk and build a separate comparison view."""
    header, *rows = records
    require(isinstance(header, dict) and type(header.get("schema")) is int and
            header == projection_header(panel, evidence), "Different projection release or observations")
    require(rows and all(isinstance(r, dict) for r in rows), "Expected projection rows")
    trees, mappings, declared, projected = {}, {}, {}, {}
    for row in rows:
        if row.get("kind") == "tree":
            tree = Tree(row)
            require(tree.key not in trees and tree.key not in evidence.trees and not tree.aliases,
                    "Repeated projection tree or unsupported aliases")
            trees[tree.key] = tree
        else:
            fields(row, "kind system tree version observations", ("origins",))
            key = tree_key(row)
            require(row["kind"] == "project" and key not in mappings and
                    isinstance(row["observations"], dict) and row["observations"],
                    "Expected one nonempty mapping per projection tree")
            mappings[key] = row["observations"]
            if "origins" in row:
                declared[key] = _declared_origins(key[0], key, evidence, row["origins"])
    require(trees.keys() == mappings.keys(), "Missing projection tree or mapping")
    for key, names in mappings.items():
        system, name, version = key
        allowed = declared.get(key)
        originals, used_origins = set(), set()
        for k, branch in names.items():
            call = evidence.observations.get(k)
            if allowed is None:
                require(call is not None and k not in projected and call["system"] == system and
                        call["method"] == "archive" and call["support"] == "reported" and
                        not call["flags"] and branch == call["branch"] and branch in trees[key].parents,
                        "Missing, repeated or ineligible projection observation")
                original = system, call["tree"], call["version"]
                require(original != key and original not in evidence.trees, "Preserve the source tree")
                originals.add(original)
            else:
                require(call is not None and k not in projected and call["system"] == system and
                        not call["flags"] and branch == call["branch"] and branch in trees[key].parents,
                        "Missing, repeated or ineligible projection observation")
                origin = (call["method"], call["support"], call["tree"], call["version"])
                require(origin in allowed, "Undeclared projection origin")
                original = system, call["tree"], call["version"]
                require(original != key and original not in evidence.trees, "Preserve the source tree")
                used_origins.add(origin)
            projected[k] = dict(call, tree=name, version=version)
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
    return digest([header, *sorted(rows, key=encode)])
