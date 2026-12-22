"""Conditional membership along the flanks of a proposed shared core."""
from itertools import combinations

import numpy as np

from .breakpoints import _display, _input, _scores, _selections, COST, NA
from .markers import eligible

FIELDS = ("columns omitted side selection error markers start_cm end_cm observed "
          "favored alternatives margin status").split()
STEP = .5
BINS = 48


def _states(n):
    groups = [()] + [g for k in range(2, n+1) for g in combinations(range(n), k)]
    states = tuple(tuple(("A" if i in g else "BCDE"[i])+"FGHI"[i] for i in range(n))
                   for g in groups)
    return groups, states


def _profile(scores, groups):
    """Best complete path through each state, including transitions from the supplied core."""
    bits = np.array([sum(1 << j for j in g) for g in groups])
    allowed = (bits[:, None] & bits) == bits
    penalty = np.where(allowed, np.where(np.eye(len(bits), dtype=bool), 0., -COST), -np.inf)
    result = np.empty_like(scores)
    result[0] = penalty[-1] + scores[0]
    for i in range(1, len(scores)):
        result[i] = (result[i-1, :, None] + penalty).max(axis=0) + scores[i]
    suffix = np.zeros(len(bits))
    for i in range(len(scores)-1, -1, -1):
        result[i] += suffix
        suffix = (penalty + scores[i] + suffix).max(axis=1)
    return result


def _labels(columns):
    return ",".join(str(c+1) for c in columns) or "none"


def _trace(data, ix, distances, columns, omit, side, origin, error, selection, markers):
    groups, states = _states(len(columns))
    names = [_labels(columns[j] for j in group) for group in groups]
    values = _scores(states, data, ix, columns, error)
    # Use increasing half-open genetic intervals on both sides. The left bin
    # starting exactly half a cM from the core belongs to the nearest bin.
    d = distances[ix]
    bins = np.ceil(d/STEP)-1 if side == "left" else np.floor(d/STEP)
    bins = bins.astype(int).clip(0, BINS-1)
    observed = np.bincount(bins, minlength=BINS)
    scores = np.zeros((BINS, len(states)))
    np.add.at(scores, bins, values)
    for i, row in enumerate(_profile(scores, groups)):
        start = origin-(i+1)*STEP if side == "left" else origin+i*STEP
        if start+STEP <= 0:
            break
        delta = row.max()-row
        choices = [names[j] for j in np.flatnonzero(delta <= 2+1e-8)]
        unique = (delta <= 1e-8).sum() == 1
        seen = int(observed[i])
        yield dict(columns=_labels(columns), omitted=omit, side=side, selection=selection,
                   error=error, markers=markers, start_cm=_display(max(0., start)),
                   end_cm=_display(start+STEP), observed=seen,
                   favored=names[row.argmax()] if seen and unique else NA,
                   alternatives="|".join(choices) if seen else NA,
                   margin=_display(np.partition(delta, 1)[1]) if seen else NA,
                   status=("unobserved" if not seen else "ambiguous" if len(choices) > 1
                           else "review_only"))


def compare(data, core, *, bounds=None):
    """Follow subsets outward. A proposed core is supplied, never inferred or dated."""
    chrom, lo, hi = _input(data, core)
    calls, cm = data["calls"], data["cm"].astype(float)
    base = (data["chrom"] == chrom) & eligible(data["ones"], data["zeros"], calls)
    rows = []
    n = calls.shape[1]
    for omitted in range(n+1):
        columns = tuple(i for i in range(n) if i+1 != omitted)
        good = base & (calls[:, columns] < 2).all(axis=1)
        for side, origin in (("left", lo), ("right", hi)):
            low, high = ((max(0., lo-BINS*STEP), lo) if side == "left" else (hi, hi+BINS*STEP))
            arm = good & (cm >= low) & (cm < high)
            if bounds is not None:
                arm &= (data["bp"] < bounds[0] if side == "left" else data["bp"] > bounds[1])
            ix = np.flatnonzero(arm)
            if side == "left":
                ix = ix[::-1]
            distance = np.abs(cm-origin)
            for selection, error, subset in _selections(ix, distance):
                for mode in (("all", "ts", "tv") if selection == "full" and not error else ("all",)):
                    kept = subset if mode == "all" else subset[data["tv"][subset] == (mode == "tv")]
                    rows.extend(_trace(data, kept, distance, columns, omitted, side, origin,
                                       error, selection, mode))
    return {"carriers": (rows, FIELDS)}
