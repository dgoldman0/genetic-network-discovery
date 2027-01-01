"""Calendar compatibility of dated samples. All years and age bounds are inclusive."""
import csv
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate, pairwise
from math import log
import re

from .model import label, number, require

MIN_AGE, MAX_AGE = 12, 60
NA = "NA"


@dataclass(frozen=True)
class Birth:
    """Birth support from an independent uniform calendar year minus uniform age."""
    first: int
    years: int
    ages: int = 1

    def __post_init__(self):
        require(all(type(v) is int for v in (self.first, self.years, self.ages))
                and self.years > 0 and self.ages > 0, "Invalid integer calendar bounds")

    @classmethod
    def observed(cls, early, late, age_min=0, age_max=0):
        require(all(type(v) is int for v in (early, late, age_min, age_max))
                and early <= late and 0 <= age_min <= age_max, "Invalid age or date interval")
        return cls(early-age_max, late-early+1, age_max-age_min+1)

    @property
    def last(self):
        return self.first + self.years + self.ages - 2

    @property
    def size(self):
        return self.years * self.ages

    @property
    @lru_cache(maxsize=1024)
    def weights(self):
        n = self.last-self.first+1
        return tuple(min(j+1, n-j, self.ages, self.years) for j in range(n))


def calendar_bounds(text):
    """Read explicit CE/BCE bounds. Never treat a BP measurement as a calendar date."""
    base = text.partition(" (")[0].strip()
    match = re.fullmatch(r"(\d+)(?:-(\d+))? (?:cal)?(BCE|CE)(?: - (\d+) (?:cal)?CE)?", base)
    if not match:
        return None
    a, b, era, cross = match.groups()
    if cross and (era != "BCE" or b):
        return None
    sign = -1 if era == "BCE" else 1
    x, y = sign*int(a), int(cross) if cross else sign*int(b or a)
    return min(x, y), max(x, y)


def calendar(people, births=None, dates=None, release=None):
    """Return distributions and provenance. Reviewed rows supersede archive text."""
    times, audit = {}, {}
    births = births or {}
    require(births.keys() <= people.keys(), "Unknown birth record")
    for who, r in people.items():
        times[who] = None
        audit[who] = ("unknown", "no calendar bounds")
        limits = calendar_bounds(r.get("date", ""))
        if who in births:
            b = births[who]
            times[who] = Birth.observed(b["early"], b["late"])
            audit[who] = ("birth", label(b["source"]))
        elif limits:
            lo, hi = limits
            if r.get("mean_ce") not in (None, "", NA) and not lo <= number(r["mean_ce"]) <= hi:
                audit[who] = ("hold", "mean outside date bounds")
                continue
            times[who] = Birth.observed(lo, hi, 0, 100)
            audit[who] = ("burial", "calendar text, age 0 to 100")
    seen = set()
    for row in dates or ():
        x, kind = row["person"], row["kind"]
        require(x in times and x not in seen and kind in {"hold", "birth", "burial"},
                "Unknown or repeated calendar row")
        require(release is not None and row["release"] == release, "Different calendar release")
        seen.add(x)
        audit[x] = (kind, label(row["source"]))
        if kind == "hold":
            times[x] = None
            continue
        ages = int(row["age_min"]), int(row["age_max"])
        require(kind == "burial" or ages == (0, 0), "Birth years already include age")
        times[x] = Birth.observed(int(row["early"]), int(row["late"]), *ages)
    return times, audit


def date_intervals(people, births, dates, release, source):
    """Return supported inclusive bounds. Never invert birth data into burial dates."""
    require(source in ("birth", "burial"), "Choose birth or burial bounds")
    dates = list(dates)
    times, audit = calendar(people, births if source == "birth" else {}, dates, release)
    if source == "birth":
        return {x: (t.first, t.last) for x, t in times.items() if t is not None}
    revised = {r["person"]: (int(r["early"]), int(r["late"])) for r in dates
               if r["kind"] == "burial"}
    return {x: revised[x] if x in revised else calendar_bounds(people[x]["date"])
            for x in people if audit[x][0] == "burial"}


def read_dates(path):
    if not path:
        return []
    with path.open(encoding="utf8", newline="") as src:
        table = csv.DictReader(src, delimiter="\t")
        fields = "release person kind early late age_min age_max source".split()
        require(table.fieldnames == fields, "Check calendar column order")
        return list(table)


def inventory(times, audit):
    for who, t in sorted(times.items()):
        kind, source = audit[who]
        yield dict(person=who, kind=kind, earliest=t.first if t else NA,
                   latest=t.last if t else NA, year_count=t.years if t else NA,
                   age_count=t.ages if t else NA, source=source)


def forward(steps=1):
    """Allowed net lag for a directed lineage with unobserved generations."""
    require(type(steps) is int and steps >= 1, "Invalid generation count")
    return ((steps*MIN_AGE, steps*MAX_AGE),)


def reverse(gaps):
    return tuple((-b, -a) for a, b in reversed(gaps))


def kin(steps=3):
    radius = forward(steps)[0][1]
    return ((-radius, radius),)


def parent(direction):
    if direction == "unknown":
        return reverse(forward()) + forward()
    require(direction in ("first", "second"), "Invalid parental direction")
    return forward() if direction == "first" else reverse(forward())


def display(value):
    return NA if value is None else float(format(float(value), ".12g"))


def _message(t, w, parent, gaps):
    # Prefix sums integrate the child year conditional on each *same* parent year.
    sums = list(accumulate(w, initial=0))
    result = [0] * (parent.last-parent.first+1)
    for lo, hi in gaps:
        for j, y in enumerate(range(parent.first-t.first, parent.last-t.first+1)):
            a, b = max(0, y+lo), min(len(w), y+hi+1)
            if a < b:
                result[j] += sums[b]-sums[a]
    return result


def mass(times, edges):
    """Exact joint probability of compatible sampled years on one constraint tree.

    Each edge is (u, v, disjoint inclusive ranges for birth[v] - birth[u]).
    A missing observation leaves the joint probability unknown.
    """
    adj = {x: [] for x in times}
    for a, b, gaps in edges:
        require(a in adj and b in adj and a != b and gaps
                and all(type(lo) is int and type(hi) is int and lo <= hi for lo, hi in gaps)
                and all(x[1] < y[0] for x, y in pairwise(gaps)), "Invalid calendar constraint")
        adj[a].append((b, gaps))
        adj[b].append((a, reverse(gaps)))
    require(adj and sum(map(len, adj.values())) == 2*(len(adj)-1), "Expected a tree")
    root = next(iter(adj))
    order, previous = [root], {root: None}
    for x in order:
        for y, gaps in adj[x]:
            if y not in previous:
                order.append(y)
                previous[y] = (x, gaps)
    require(len(order) == len(adj), "Disconnected calendar tree")
    if any(t is None for t in times.values()):
        return None
    values = {x: times[x].weights for x in times}
    denominator = 1
    for x in reversed(order):
        denominator *= times[x].size
        if x == root:
            return Fraction(sum(values[x]), denominator)
        p, gaps = previous[x]
        msg = _message(times[x], values.pop(x), times[p], gaps)
        values[p] = [v*w for v, w in zip(values[p], msg, strict=True)]


@lru_cache(maxsize=32768)
def chain_mass(births, rules):
    require(len(births) == len(rules)+1, "Missing calendar step")
    return mass(dict(enumerate(births)), [(i, i+1, g) for i, g in enumerate(rules)])


def lag_likelihood(probability, rules):
    """Log marginal date likelihood with uniform allowed net lags, conditional on root."""
    if probability is None:
        return NA
    if not probability:
        return "-inf"
    return round(log(probability.numerator)-log(probability.denominator)
                 - sum(log(sum(b-a+1 for a, b in gaps)) for gaps in rules), 10)


def pair_dates(a, b, steps=3):
    """Keep genetic scores elsewhere. An absent date never supplies a zero."""
    all_rules = {"kin": kin(steps), "siblings": ((MIN_AGE-MAX_AGE, MAX_AGE-MIN_AGE),)}
    for k in range(1, steps+1):
        all_rules[f"ab_{k}"] = forward(k)
        all_rules[f"ba_{k}"] = reverse(forward(k))
    row = {}
    for name, rule in all_rules.items():
        p = chain_mass((a,b), (rule,))
        row[name] = display(p)
        row["log_"+name] = lag_likelihood(p, (rule,))
    return row


def family_mass(model, times):
    """Integrate the observed roles of each of the existing three-person templates."""
    def part(a, b, gaps):
        return chain_mass((times[a], times[b]), (gaps,))
    kind, steps = model.kind, model.steps
    sibling = ((MIN_AGE-MAX_AGE, MAX_AGE-MIN_AGE),)
    if kind == "unrelated":
        return Fraction(1)
    if kind.startswith("only"):
        return part(*kind[4:], forward(steps[0]))
    if kind.startswith("siblings") and len(kind) > len("siblings"):
        return part(*kind[-2:], sibling)
    if kind == "siblings":
        # Their parents can share a feasible year exactly when the range is <=48.
        # Partition by the first role attaining the minimum to avoid counting ties twice.
        def one(i):
            order = "ABC"
            d = MAX_AGE-MIN_AGE
            return mass(times, [(order[i], x, ((int(j<i), d),))
                                for j, x in enumerate(order) if i != j])
        if any(t is None for t in times.values()):
            return None
        return sum(one(i) for i in range(3))
    if kind == "parent_siblings":
        # B can parent both A and C. The unobserved other parent can be B's age.
        rules = (reverse(forward()), forward())
    else:
        u, v = forward(steps[0]), forward(steps[1])
        rules = {"descent": (u,v), "reverse": (reverse(u),reverse(v)),
                 "separate": (u,reverse(v)), "branches": (reverse(u),v)}[kind]
    return chain_mass(tuple(times[x] for x in "ABC"), rules)
