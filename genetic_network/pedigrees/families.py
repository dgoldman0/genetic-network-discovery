"""Small acyclic pedigrees. Each edge denotes one generation, never a segment."""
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
