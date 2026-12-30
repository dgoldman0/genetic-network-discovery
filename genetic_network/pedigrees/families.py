"""Small acyclic pedigrees. Each edge denotes one generation, never a segment."""
from collections import defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
from math import log2

from ..model import require

ROLES = ("A", "B", "C")
PAIRS = (("A", "B"), ("B", "C"), ("A", "C"))


@dataclass(frozen=True)
class Family:
    kind: str
    edges: tuple
    steps: tuple = ()

    @property
    def name(self):
        return "_".join((self.kind, *map(str, self.steps)))

    def parents(self):
        parents = {p: [] for p in ROLES}
        for parent, child in self.edges:
            parents.setdefault(parent, [])
            parents.setdefault(child, []).append(parent)
        ordered = {}
        while parents:
            ready = [p for p, pp in parents.items() if set(pp) <= ordered.keys()]
            require(ready, "Cyclic pedigree")
            for p in sorted(ready):
                pp = tuple(parents.pop(p))
                require(len(set(pp)) == len(pp) <= 2, "Invalid parents")
                ordered[p] = pp
        return ordered

    def degrees(self):
        """Expected relationship for the outbred templates, zero denotes unrelated."""
        parents = self.parents()
        order = list(parents)

        @lru_cache(None)
        def r(x, y):
            if x == y:
                return 1.
            if order.index(x) < order.index(y):
                x, y = y, x
            return sum(r(p, y) for p in parents[x]) / 2

        return tuple(round(-log2(v)) if (v := r(x, y)) else 0 for x, y in PAIRS)

    def feasible(self, births, directions=(), generation=(12, 60)):
        """Test joint date feasibility as difference constraints with a common calendar."""
        if not set(directions) <= set(self.edges):
            return False
        lo, hi = generation
        require(0 < lo <= hi, "Check parental age bounds")
        vertices = [None, *self.parents()]
        constraints = []
        for person, (early, late) in births.items():
            require(person in ROLES and early <= late, "Invalid birth range")
            constraints.extend([(None, person, late), (person, None, -early)])
        for x, y in self.edges:
            constraints.extend([(x, y, hi), (y, x, -lo)])
        distance = dict.fromkeys(vertices, 0)
        for _ in vertices:
            changed = False
            for x, y, bound in constraints:
                if distance[y] > distance[x] + bound:
                    distance[y] = distance[x] + bound
                    changed = True
            if not changed:
                return True
        return False


def lineage(a, b, d):
    require(1 <= d <= 8, "Unsupported lineage length")
    path = [a, *(f"{a}{b}{i}" for i in range(1, d)), b]
    return tuple(zip(path, path[1:]))


@lru_cache(None)
def families():
    result = [Family("unrelated", ())]
    for a, b in (*PAIRS, *((y,x) for x,y in PAIRS)):
        for d in range(1, 5):
            result.append(Family("only"+a+b, lineage(a, b, d), (d,)))
    for x, y in [*product(range(1, 4), repeat=2), (4, 4)]:
        for kind, left, right in (("descent", "AB", "BC"), ("reverse", "BA", "CB"),
                                  ("separate", "AB", "CB"), ("branches", "BA", "BC")):
            result.append(Family(kind, lineage(*left, x)+lineage(*right, y), (x, y)))
    result.append(Family("siblings", tuple(product("XY", "ABC"))))
    result.append(Family("parent_siblings", tuple(product("BX", "AC"))))
    # Full siblings on just one arm are also first-degree relatives.
    for a, b in combinations(ROLES, 2):
        result.append(Family("siblings"+a+b, tuple(product("XY", (a, b)))))
    return tuple(result)


@dataclass(frozen=True)
class DirectedPedigrees:
    """Extracted nuclear and multi-generation structures from directed parent-child edges."""

    parent_child: tuple[tuple[str, str], ...]
    full_siblings: tuple[tuple[str, str], ...]
    trios: tuple[tuple[str, str, str], ...]
    chains_3gen: tuple[tuple[str, str, str], ...]
    chains_4gen: tuple[tuple[str, str, str, str], ...]
    cyclic_nodes: tuple[str, ...]
    multi_parent_children: dict[str, tuple[str, ...]]


def extract_directed_pedigrees(parent_child, full_siblings=(), *, infer_siblings_from_trios=False):
    """Extract trios, 3-/4-generation chains, and cycle/parent-count audits from directed edges.

    `parent_child` yields `(parent, child)` pairs; `full_siblings` yields undirected `(a, b)` pairs.
    """
    pc_set = set()
    parents_of = defaultdict(set)
    children_of = defaultdict(set)
    nodes = set()
    for p, c in parent_child:
        require(p != c, f"Self-loop parent-child edge: {p}")
        pc_set.add((p, c))
        parents_of[c].add(p)
        children_of[p].add(c)
        nodes.add(p)
        nodes.add(c)

    # Kahn topological audit for directed cycles
    indeg = {u: len(parents_of[u]) for u in nodes}
    queue = deque(sorted(u for u, d in indeg.items() if d == 0))
    visited = 0
    while queue:
        u = queue.popleft()
        visited += 1
        for v in sorted(children_of[u]):
            indeg[v] -= 1
            if indeg[v] == 0:
                queue.append(v)
    cyclic_nodes = tuple(sorted(u for u, d in indeg.items() if d > 0))

    multi_parent = {
        c: tuple(sorted(ps)) for c, ps in sorted(parents_of.items()) if len(ps) > 2
    }
    trios = tuple(
        (ps[0], ps[1], c)
        for c, pset in sorted(parents_of.items())
        if len(pset) == 2
        for ps in (sorted(pset),)
    )

    fs_set = set()
    for a, b in full_siblings:
        require(a != b, f"Self-loop sibling pair: {a}")
        fs_set.add((a, b) if a < b else (b, a))
    if infer_siblings_from_trios:
        by_couple = defaultdict(list)
        for p1, p2, c in trios:
            by_couple[(p1, p2)].append(c)
        for kids in by_couple.values():
            for a, b in combinations(sorted(kids), 2):
                fs_set.add((a, b))

    chains_3 = sorted(
        (gp, p, c)
        for gp, p in pc_set
        for c in children_of[p]
        if c != gp
    )
    chains_4 = sorted(
        (ggp, gp, p, c)
        for ggp, gp, p in chains_3
        for c in children_of[p]
        if c not in (ggp, gp)
    )
    return DirectedPedigrees(
        parent_child=tuple(sorted(pc_set)),
        full_siblings=tuple(sorted(fs_set)),
        trios=trios,
        chains_3gen=tuple(chains_3),
        chains_4gen=tuple(chains_4),
        cyclic_nodes=cyclic_nodes,
        multi_parent_children=multi_parent,
    )
