"""Release-bound observations and reviewed, version-specific branch relationships."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import re

from ..model import decode, encode, label, require
from ..reconsider import pair

SYSTEMS = ("Y", "mt")
POSITIVE = {"same_label", "same_branch", "ancestor", "descendant"}


def read(path):
    """Read a lineage file or a pedigree evidence file, rejecting repeated JSON keys."""
    return [decode(line) for line in Path(path).read_text(encoding="utf-8").splitlines()]


def digest(value):
    return sha256(encode(value).encode()).hexdigest()


def fields(row, names, optional=()):
    required = set(names.split())
    require(isinstance(row, dict) and set(row) - set(optional) == required,
            f"Expected fields {names}")


def reference(row):
    label(row["source"])
    require(re.fullmatch("[0-9a-f]{64}", label(row["source_sha256"])), "Invalid source digest")


def tree_key(row):
    system = row["system"]
    require(system in SYSTEMS, "Expected Y or mt")
    return system, label(row["tree"]), label(row["version"])


class Tree:
    """A rooted tree with explicit aliases to canonical nodes. No prefix matching."""
    def __init__(self, row):
        fields(row, "kind system tree version parents aliases source source_sha256")
        reference(row)
        self.key = tree_key(row)
        parents, aliases = row["parents"], row["aliases"]
        require(isinstance(parents, dict) and isinstance(aliases, dict)
                and list(parents.values()).count(None) == 1, "Expected one tree root")
        for node, parent in parents.items():
            label(node)
            require(parent is None or label(parent) in parents, "Unknown parent branch")
        for name, node in aliases.items():
            require(label(name) not in parents and label(node) in parents, "Invalid branch alias")
        # Validate disconnected cycles too, without depending on recursion depth.
        done = {None}
        for node in parents:
            path = set()
            while node not in done:
                require(node not in path, "Cyclic lineage tree")
                path.add(node)
                node = parents[node]
            done.update(path)
        self.parents, self.aliases = parents, aliases

    def path(self, name):
        node = self.aliases.get(name, name)
        result = []
        while node in self.parents:
            result.append(node)
            node = self.parents[node]
        return result


def reliable(row):
    return row["support"] == "supported" and not row["flags"]


def blank_archive(row):
    """An unflagged archive record carrying no branch (e.g. an archive placeholder)."""
    return (row["method"] == "archive" and row["branch"] is None
            and row["support"] == "uncertain" and not row["flags"])


def compare(left, right, trees, labels_only=False):
    """Compare two observations in the same system, oriented from left to right."""
    require(left["system"] == right["system"], "Different lineage systems")
    a, b = left["branch"], right["branch"]
    if (not a or not b or left["support"] == "uncertain" or right["support"] == "uncertain"
            or left["flags"] or right["flags"]):
        return "unresolved", None
    if not labels_only and left["tree"] and right["tree"]:
        key = tree_key(left)
        if key != tree_key(right):
            return "incomparable", None
        if key in trees:
            x, y = trees[key].path(a), trees[key].path(b)
            if not x or not y:
                return "unresolved", None
            if x[0] == y[0]:
                return "same_branch", x[0]
            if x[0] in y:
                return "ancestor", x[0]
            if y[0] in x:
                return "descendant", y[0]
            ancestors = set(y)
            shared = next(node for node in x if node in ancestors)
            return ("conflict" if reliable(left) and reliable(right) else "unresolved"), shared
    return ("same_label", a) if a == b else ("different_label", None)


def validate_observation(row):
    fields(row, "kind person system assay id source source_sha256 method tree version "
           "branch resolution support flags", ("markers",))
    reference(row)
    for field in ("person", "assay", "id", "resolution"):
        label(row[field])
    require(row["system"] in SYSTEMS and row["method"] in ("archive", "markers"),
            "Invalid lineage system or method")
    if row["tree"] is not None or row["version"] is not None:
        tree_key(row)
    require(row["support"] in ("reported", "supported", "uncertain"), "Unknown support")
    if row["branch"] is None:
        require(row["support"] == "uncertain", "A missing branch is unresolved")
    else:
        name = label(row["branch"]).strip().lower()
        require(name not in {"..", ".", "na", "unknown", "?", "-"} and not name.startswith("n/a"),
                "Use null for an unavailable branch")
    flags = row["flags"]
    require(isinstance(flags, list) and len({label(f) for f in flags}) == len(flags),
            "Invalid or repeated quality flags")
    if "markers" in row:
        markers = row["markers"]
        fields(markers, "source source_sha256 build orientation supporting conflicting missing callable")
        reference(markers)
        for value in markers.values():
            label(value)


def master(profile):
    value = profile.get("master_id")
    if value is None or value in ("", "..", "NA", "unknown"):
        return None
    return label(value)


def eligible(panel):
    # Check the whole register. A duplicate with no observations may itself be reserved.
    identities = {who: master(profile) for who, profile in panel.people.items()}
    counts = Counter(identities.values())
    return panel.modern | {who for who, key in identities.items()
                           if who not in panel.reserved and (key is None or counts[key] == 1)}


def check_pair(people, a, b):
    require(a != b and {a, b} <= people, "Unknown, repeated or reserved person")
    return pair(a, b)


def unpack(panel, records):
    header, *rows = records
    fields(header, "kind schema release")
    require(header["kind"] == "lineages" and type(header["schema"]) is int
            and header["schema"] == 1, "Unknown lineage format")
    require(header["release"] == panel.digest, "Different lineage release")
    require(all(isinstance(row, dict) for row in rows), "Expected lineage objects")
    return rows


def verify_map(panel, source, mapping):
    """Verify a reviewed one-to-one mapping within one source of a union."""
    fields(mapping, "kind network source_release target_release people source source_sha256")
    reference(mapping)
    name, ids = label(mapping["network"]), mapping["people"]
    require(mapping["source_release"] == source.digest and mapping["target_release"] == panel.digest
            and source.digest != panel.digest, "Incorrect mapping release")
    require(not any("networks" in p for p in source.people.values()), "Expected original source panel")
    require(isinstance(ids, dict) and ids and ids.keys() <= eligible(source)
            and set(ids.values()) <= eligible(panel) and len(set(ids.values())) == len(ids),
            "Unknown, reserved or duplicate mapped identity")
    for old, new in ids.items():
        if old in source.modern or new in panel.modern:
            require(old == new and old in source.modern and new in panel.modern,
                    "Unverified participant mapping")
            continue
        before, after = source.people[old], panel.people[new]
        membership = after.get("networks")
        require(isinstance(membership, list) and name in membership
                and before["assay"] == after["assay"], "Check network membership and assay")
        a, b = master(before), master(after)
        if old != new or a is not None:
            require(a is not None and a == b, "Unverified historical identity")
    return ids


class Evidence:
    """Validated input for one search. Mappings are rechecked against live source panels."""
    def __init__(self, panel, records, sources=None):
        self.people = eligible(panel)
        self.calls = defaultdict(list)
        self.holds = set()
        self.trees, self.tree_rows = {}, {}
        self.projected, self.projection_trees = {}, {}
        self.crosswalked, self.crosswalk_rows = {}, {}
        self.observations, self.origins = {}, defaultdict(dict)
        rows = unpack(panel, records)
        mappings = [r for r in rows if r["kind"] == "mapping"]
        sources = sources or {}
        names = {label(r["network"]) for r in mappings}
        require(names == sources.keys() and len(names) == len(mappings),
                "Supply each mapped source exactly once")
        union = any("networks" in p for p in panel.people.values())
        require(bool(mappings) == union, "A union needs explicit source mappings")
        local = [r for r in rows if r["kind"] != "mapping"]
        require(not union or all(r["kind"] in ("tree", "hold") for r in local),
                "Union observations must come through a verified mapping")
        self._add(panel, local, None, None)
        participants = set()
        releases = set()
        for mapping in mappings:
            name = mapping["network"]
            source, source_records = sources[name]
            ids = verify_map(panel, source, mapping)
            require(source.digest not in releases, "Source release supplied under multiple names")
            releases.add(source.digest)
            shared = source.modern.intersection(ids)
            require(not shared & participants, "Repeated participant across networks")
            participants.update(shared)
            self._add(source, unpack(source, source_records), name, ids)
        for key, row in sorted(self.observations.items()):
            self.calls[row["person"], row["system"]].append(key)
        self.mappings = sorted(mappings, key=encode)

    def _add(self, panel, rows, network, ids):
        people = eligible(panel)

        def mapped(person):
            require(person in people and (ids is None or person in ids),
                    "Unknown, reserved, duplicate or unmapped person")
            return person if ids is None else ids[person]

        for row in rows:
            if row["kind"] == "tree":
                tree = Tree(row)
                require(self.tree_rows.setdefault(tree.key, row) == row,
                        "Conflicting tree definition")
                self.trees[tree.key] = tree
            elif row["kind"] == "hold":
                fields(row, "kind a b source")
                label(row["source"])
                self.holds.add(check_pair(self.people, mapped(row["a"]), mapped(row["b"])))
            else:
                require(row["kind"] == "observation", "Unknown lineage record")
                validate_observation(row)
                # IDs identify original observations within a source artifact, across exports.
                key = digest([row["source_sha256"], row["id"]])
                call = dict(row, person=mapped(row["person"]), flags=sorted(row["flags"]))
                origin = dict(network=network, panel=panel.name, release=panel.digest,
                              person=row["person"], assay=call.pop("assay"), source=call.pop("source"))
                require(self.observations.setdefault(key, call) == call,
                        "Conflicting reuse of a source observation")
                self.origins[key][encode(origin)] = origin
