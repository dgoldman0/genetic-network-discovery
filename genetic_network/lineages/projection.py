"""Compare selected archive names on another reference without changing the reported calls."""
from ..model import encode, require
from .evidence import Tree, digest, fields, tree_key


def projection_header(panel, evidence):
    """Bind the review to a panel and the complete set of reconciled source observations."""
    return dict(kind="projection", schema=1, release=panel.digest,
                observations_sha256=digest(evidence.observations))


def project(panel, evidence, records):
    """Validate an explicit exact-name crosswalk and build a separate comparison view."""
    header, *rows = records
    require(isinstance(header, dict) and type(header.get("schema")) is int and
            header == projection_header(panel, evidence), "Different projection release or observations")
    require(rows and all(isinstance(r, dict) for r in rows), "Expected projection rows")
    trees, mappings, projected = {}, {}, {}
    for row in rows:
        if row.get("kind") == "tree":
            tree = Tree(row)
            require(tree.key not in trees and tree.key not in evidence.trees and not tree.aliases,
                    "Repeated projection tree or unsupported aliases")
            trees[tree.key] = tree
        else:
            fields(row, "kind system tree version observations")
            key = tree_key(row)
            require(row["kind"] == "project" and key not in mappings and
                    isinstance(row["observations"], dict) and row["observations"],
                    "Expected one nonempty mapping per projection tree")
            mappings[key] = row["observations"]
    require(trees.keys() == mappings.keys(), "Missing projection tree or mapping")
    for key, names in mappings.items():
        system, name, version = key
        originals = set()
        for k, branch in names.items():
            call = evidence.observations.get(k)
            require(call is not None and k not in projected and call["system"] == system and
                    call["method"] == "archive" and call["support"] == "reported" and
                    not call["flags"] and branch == call["branch"] and branch in trees[key].parents,
                    "Missing, repeated or ineligible projection observation")
            original = system, call["tree"], call["version"]
            require(original != key and original not in evidence.trees, "Preserve the source tree")
            originals.add(original)
            projected[k] = dict(call, tree=name, version=version)
        require(len(originals) == 1, "Cannot combine different source tree versions")
    # Add only validated, labelled reference definitions. Source observations remain intact.
    for row in rows:
        if row["kind"] == "tree":
            key = tree_key(row)
            evidence.tree_rows[key] = row
    evidence.projected = projected
    evidence.projection_trees = trees
    return digest([header, *sorted(rows, key=encode)])
