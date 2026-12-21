"""Report uncertainty in experimental pedigree fits without combining marker scores."""

from dataclasses import dataclass
from math import isfinite

from ..diagnostic import MARGIN
from ..inference import winners


@dataclass(frozen=True)
class Omission:
    """A change in rank or plausible histories when a chromosome is left out."""

    chromosome: int
    leaders: tuple[str, ...]
    retained: tuple[str, ...]
    gap: float


@dataclass(frozen=True)
class Selection:
    """One marker selection. Changes list the chromosomes whose omission matters."""

    status: str
    leaders: tuple[str, ...]
    retained: tuple[str, ...]
    gap: float | None
    tested: tuple[int, ...]
    changes: tuple[Omission, ...]

    @property
    def changed_leaders(self):
        return tuple(c.chromosome for c in self.changes if c.leaders != self.leaders)

    @property
    def changed_retained(self):
        return tuple(c.chromosome for c in self.changes if c.retained != self.retained)


@dataclass(frozen=True)
class Report:
    """A preference is conditional on the histories supplied and always for review."""

    status: str
    preference: str | None
    different_leaders: bool | None
    all: Selection
    tv: Selection
    decision: str = "review_only"


def describe(fit):
    """Distinguish a unique rank from a single history within the review margin."""
    scores = fit.scores()
    if not scores:
        return Selection("insufficient_data", (), (), None, (), ())
    if not all(isfinite(score) for score in scores.values()):
        raise ValueError("Nonfinite pedigree score")
    ordered = sorted(scores.values(), reverse=True)
    gap = ordered[0] - ordered[1] if len(ordered) > 1 else None
    leaders, retained = fit.top, fit.retained
    if len(scores) == 1:
        status = "one_candidate"
    elif len(leaders) > 1:
        status = "tied"
    elif len(retained) > 1:
        status = "close_alternatives"
    else:
        status = "single_preference"

    tested = tuple(fit.chromosomes) if len(fit.chromosomes) > 1 and gap is not None else ()
    changes = []
    for chromosome in tested:
        reduced = fit.scores(omit=chromosome)
        first, close = winners(reduced), winners(reduced, MARGIN)
        if first != leaders or close != retained:
            high, second = sorted(reduced.values(), reverse=True)[:2]
            changes.append(Omission(chromosome, tuple(first), tuple(close), high - second))
    return Selection(status, tuple(leaders), tuple(retained), gap, tested, tuple(changes))


def assess(fits):
    """Review the paired all-marker and transversion fits from one Comparison.fit."""
    both = fits["all"], fits["tv"]
    full, tv = map(describe, both)
    different = preference = None
    if not full.leaders or not tv.leaders:
        status = "insufficient_data"
    else:
        if both[0].contributions.keys() != both[1].contributions.keys():
            raise ValueError("Both selections must compare the same histories")
        different = full.leaders != tv.leaders
        if full.status == "one_candidate":
            status = "one_candidate"
        elif set(full.retained).isdisjoint(tv.retained):
            status = "marker_disagreement"
        elif len(full.retained) > 1 or len(tv.retained) > 1:
            status = "ambiguous"
        elif not full.tested or not tv.tested:
            status = "sensitivity_unavailable"
        elif full.changed_retained or tv.changed_retained:
            status = "chromosome_sensitive"
        else:
            status = "stable_preference"
            preference, = full.retained
    return Report(status, preference, different, full, tv)
