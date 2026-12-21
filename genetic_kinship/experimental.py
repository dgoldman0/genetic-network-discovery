"""Exact comparisons of small, explicitly specified pedigrees.

This experimental interface assumes reviewed single-allele data. It does not
enumerate genealogies, infer ages or read a network. Edges are (parent, child).
"""
from dataclasses import dataclass
from tempfile import TemporaryDirectory

import numpy as np

from . import pathmodel
from .diagnostic import MARGIN, likelihoods
from .inference import winners
from .markers import audit, eligible, select, validate

MAX_STATES = 4096
MAX_PEOPLE = 32
MAX_MODELS = 128


def _label(value):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("Expected a nonempty name")
    return value


@dataclass(frozen=True)
class Pedigree:
    """Use one name everywhere a person occurs, including unsampled ancestors."""
    name: str
    edges: tuple

    def __post_init__(self):
        _label(self.name)
        links = set()
        for edge in self.edges:
            if not isinstance(edge, (tuple, list)) or len(edge) != 2:
                raise ValueError("Expected (parent, child) links")
            parent, child = map(_label, edge)
            if parent == child:
                raise ValueError("A person cannot parent themselves")
            links.add((parent, child))
        object.__setattr__(self, "edges", tuple(sorted(links)))


@dataclass(frozen=True)
class _History:
    name: str
    pedigree: tuple


def _compile(people, candidate):
    """Bind observed indices to call columns and order all nodes parents first."""
    parents = {x: set() for x in people}
    for parent, child in candidate.edges:
        parents.setdefault(parent, set())
        parents.setdefault(child, set()).add(parent)
        if len(parents[child]) > 2:
            raise ValueError(f"More than two parents for {child}")
    if len(parents) > MAX_PEOPLE:
        raise ValueError("Too many people in the pedigree")

    # Trace from the observations to detect misspelled children and unused branches.
    used = set()
    pending = list(people)
    while pending:
        x = pending.pop()
        if x not in used:
            used.add(x)
            pending.extend(parents[x])
    if parents.keys() != used:
        raise ValueError("Every unsampled person must be an ancestor of an observed person")
    ids = (*people, *sorted(used.difference(people)))
    index = {x: i for i, x in enumerate(ids)}
    order = {}
    while parents:
        ready = [x for x in parents if parents[x] <= order.keys()]
        if not ready:
            raise ValueError("Directed cycle in pedigree")
        for x in sorted(ready):
            order[x] = tuple(index[p] for p in sorted(parents.pop(x)))
    return _History(candidate.name, tuple((index[x], pp) for x, pp in order.items()))


@dataclass(frozen=True)
class Fit:
    """One marker selection. Only the listed chromosomes have observations."""
    sites: int
    fewest_calls: int
    chromosomes: tuple
    contributions: dict

    @property
    def status(self):
        return "review_only" if self.contributions else "insufficient_data"

    def scores(self, omit=None):
        """Total log ratios with an optional observed chromosome omitted."""
        if omit is not None and omit not in self.chromosomes:
            raise ValueError("Cannot omit an unobserved chromosome")
        return {name: float(values.sum() - (0 if omit is None else values[omit-1]))
                for name, values in self.contributions.items()}

    @property
    def top(self):
        return winners(self.scores())

    @property
    def retained(self):
        return winners(self.scores(), MARGIN)


class Comparison:
    """Compile a fixed set once, then fit independent observations in the same order."""

    def __init__(self, people, candidates):
        if isinstance(people, str):
            raise ValueError("Supply a sequence of observed identifiers")
        self.people = tuple(map(_label, people))
        n = len(self.people)
        if not 3 <= n <= 6 or len(set(self.people)) != n:
            raise ValueError("Supply three to six distinct observed people")
        histories = []
        seen = {}
        states = 0
        for candidate in candidates:
            if not isinstance(candidate, Pedigree):
                raise ValueError("Expected Pedigree instances")
            if candidate.name in seen:
                if seen[candidate.name] != candidate.edges:
                    raise ValueError("Conflicting histories with the same name")
                continue
            if candidate.edges in seen.values():
                raise ValueError("Repeated pedigree under a different name")
            seen[candidate.name] = candidate.edges
            history = _compile(self.people, candidate)
            states += 1 << len(pathmodel.active_meioses(history))
            if states > MAX_STATES or len(seen) > MAX_MODELS:
                raise ValueError("Candidate set exceeds the exact state or history limit")
            histories.append(history)
        if not histories:
            raise ValueError("Supply at least one candidate")
        self.names = tuple(seen)
        self.states = states
        self._kernel = pathmodel.Kernel(n, histories=histories)
        with TemporaryDirectory() as tmp:
            self._forward = pathmodel.engine(tmp)

    def fit(self, data):
        """Return separate fits and the shared selection audit for unspaced arrays."""
        if tuple(data["people"]) != self.people:
            raise ValueError("Observation order does not match the comparison")
        if data.get("marker_stage", "unspaced") != "unspaced":
            raise ValueError("Supply observations before marker spacing")
        validate(data)
        if data["calls"].shape[1] != len(self.people):
            raise ValueError("Expected one column of calls per observed person")
        if eligible(data["ones"], data["zeros"], data["calls"]).any():
            maps = select(data)
        else:
            maps = {key: np.empty(0, np.intp) for key in ("all", "tv")}

        results = {}
        for mode, idx in maps.items():
            counts = (data["calls"][idx] < 2).sum(axis=0)
            chrom = tuple(map(int, np.unique(data["chrom"][idx])))
            contributions = {}
            if counts.all():
                values = likelihoods(self._forward, data, data["calls"], idx, kernel=self._kernel)
                contributions = dict(zip(self.names, values, strict=True))
            results[mode] = Fit(len(idx), int(counts.min()), chrom, contributions)
        return results, audit(data, maps)
