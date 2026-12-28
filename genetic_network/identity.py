"""Read reviewed identity decisions before selecting people or counting observations."""
import csv
from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
from pathlib import Path
from types import MappingProxyType

from .model import Panel, decode, label, require
from .pedigrees.search import Layer


@dataclass(frozen=True)
class Selection:
    """One decision per supplied row. Indices address the original roster."""
    collection: str
    release: str
    profiles: tuple
    roles: tuple
    excluded: frozenset
    reasons: tuple

    @property
    def indices(self):
        return tuple(i for i, reason in enumerate(self.reasons) if reason == "keep")

    @property
    def masters(self):
        return tuple(self.profiles[i][1] for i in self.indices)


def _profiles(rows):
    for row in rows:
        require(isinstance(row, (list, tuple)) and len(row) == 2,
                "Expected (genetic identifier, master identifier) pairs")
        yield label(row[0]), label(row[1])


class Registry:
    """A canonical registry and its filtered pedigree graph, bound to one collection."""

    def __init__(self, folder, *, collection):
        source = _Sources(folder, collection)
        graph = [decode(line) for line in source.read("merged.jsonl").splitlines()]
        require(graph and graph[0].get("protocol") == "canonical-registry-v1",
                "Expected a canonical registry")
        panel = Panel(graph)
        require(panel.digest == source.pins["merged.jsonl"]["sha256"], "Noncanonical graph")
        masters = _identities(panel.people, source)
        dropped = _duplicates(panel.people, source)
        records = [decode(line) for line in source.read("context/merged/pedigrees.jsonl").splitlines()]
        # The validation reader checks every review against the full set
        # of arms and links, including agreement on both ends of every hold.
        reviews = "context/merged/validation.jsonl"
        path = source.root / reviews
        require(reviews in source.pins and path.stat().st_size == int(source.pins[reviews]["bytes"]),
                "Missing or incomplete pair reviews")
        layer = Layer(panel, records, validation=path, exclude_held=True)
        require(layer.validation.digest == source.pins[reviews]["sha256"], "Pair review digest mismatch")
        self._source = source
        self.maps = MappingProxyType(dict(graph[0].get("maps", {})))
        self.collection = collection
        self.release = panel.digest
        self.layer = layer
        self.masters = MappingProxyType(masters)
        self.dropped = MappingProxyType(dropped)
        self.held = frozenset(x for pair in layer.holds for x in pair)
        self._reserved = frozenset(panel.reserved)
        self._people = frozenset(masters.values())

    def read_file(self, name):
        """Read a companion file only after checking its pinned size and digest."""
        return self._source.read(name)

    def _reason(self, genetic, master):
        if genetic in self.dropped:
            return "dropped"
        require(self.masters.get(genetic) == master, "Unresolved registry identity")
        if genetic in self.held:
            return "held"
        if genetic in self._reserved:
            return "reserved"
        return "keep"

    def require_roles(self, profiles):
        """Reject a proposed group if a role would repeat or substitute a person."""
        seen = set()
        for genetic, master in _profiles(profiles):
            require(self._reason(genetic, master) == "keep" and master not in seen,
                    "Ineligible or repeated person in selected roles")
            seen.add(master)
        return frozenset(seen)

    def screen(self, profiles, *, roles=(), excluded=()):
        """Select reference or support rows, excluding roles and additional master IDs."""
        roles = tuple(_profiles(roles))
        require(not isinstance(excluded, str), "Supply a collection of excluded master identifiers")
        blocked = self.require_roles(roles).union(excluded)
        require(blocked <= self._people, "Unknown excluded master identifier")
        profiles = tuple(_profiles(profiles))
        seen, reasons = set(), []
        for genetic, master in profiles:
            reason = self._reason(genetic, master)
            if reason == "keep":
                if master in blocked:
                    reason = "excluded"
                elif master in seen:
                    reason = "repeat"
                else:
                    seen.add(master)
            reasons.append(reason)
        return Selection(self.collection, self.release, profiles, roles, blocked, tuple(reasons))

    def check_splits(self, *groups):
        """Check disjoint groups of genetic identifiers, including retired assays."""
        seen = set()
        for group in groups:
            require(not isinstance(group, str), "Supply a group of genetic identifiers")
            people = set()
            for name in group:
                # Resolve aliases only for splitting. They never supply calls.
                key = self.dropped.get(label(name), name)
                require(key in self.masters, "Unresolved registry identity")
                people.add(self.masters[key])
            require(people.isdisjoint(seen), "One person appears in multiple splits")
            seen.update(people)


def _rows(raw, fields):
    rows = csv.DictReader(StringIO(raw.decode("utf-8")), delimiter="\t", quoting=csv.QUOTE_NONE)
    names = rows.fieldnames
    require(names and len(names) == len(set(names)) and set(fields.split()) <= set(names),
            "Missing or repeated identity field")
    for row in rows:
        require(None not in row and None not in row.values(), "Malformed identity row")
        yield row


class _Sources:
    def __init__(self, folder, collection):
        self.root = Path(folder).resolve()
        manifest = (self.root / "checksums.tsv").read_bytes()
        require(sha256(manifest).hexdigest() == collection, "Registry collection digest mismatch")
        self.pins = {}
        for row in _rows(manifest, "file bytes sha256"):
            name = label(row["file"])
            require(name not in self.pins and not Path(name).is_absolute()
                    and ".." not in Path(name).parts and Path(name).as_posix() == name,
                    "Invalid registry file name")
            self.pins[name] = row

    def read(self, name):
        require(name in self.pins, "Missing registry input " + name)
        pin = self.pins[name]
        data = (self.root / name).read_bytes()
        require(len(data) == int(pin["bytes"]) and sha256(data).hexdigest() == pin["sha256"],
                "Registry digest mismatch for " + name)
        return data


def _identities(people, source):
    masters, shared = {}, set()
    for key, row in people.items():
        master = label(row.get("master_id"))
        require(master not in ("..", "NA", "unknown"), "Missing master identifier")
        masters[key] = master
        owners = row.get("source_networks")
        require(isinstance(owners, list) and owners and all(label(x) for x in owners)
                and len(set(owners)) == len(owners), "Invalid panel memberships")
        if len(owners) > 1:
            shared.add(key)
    require(len(set(masters.values())) == len(masters), "Ambiguous master identifier")
    for row in _rows(source.read("identities.tsv"), "id master_id assay networks"):
        key = row["id"]
        require(key in shared and row["master_id"] == masters[key]
                and row["assay"] == people[key]["assay"]
                and row["networks"].split(",") == people[key]["source_networks"],
                "Conflicting cross-panel identity")
        shared.remove(key)
    require(not shared, "Missing cross-panel identity")
    return masters


def _duplicates(people, source):
    dropped, representatives = {}, set()
    for name in source.pins:
        if not (name.startswith("context/") and name.endswith("/duplicate_clusters.tsv")):
            continue
        require(len(name.split("/")) == 3, "Invalid duplicate ledger path")
        owner = name.split("/")[1]
        # Cluster numbers are local to a panel, even for overlapping cohorts.
        clusters = set()
        for row in _rows(source.read(name), "cluster_id representative dropped size"):
            cluster, rep = label(row["cluster_id"]), row["representative"]
            require(cluster not in clusters and rep in people and rep not in representatives
                    and owner in people[rep]["source_networks"], "Invalid duplicate representative")
            clusters.add(cluster)
            representatives.add(rep)
            members = row["dropped"].split(",")
            require(len(members) + 1 == int(row["size"]), "Incorrect duplicate cluster size")
            for member in members:
                require(label(member) not in people and member not in dropped, "Ambiguous duplicate")
                dropped[member] = rep
    return dropped
