"""Local copy assignments for unphased single-allele observations. No age model."""
from functools import lru_cache
from itertools import combinations, product

import numpy as np

from .markers import eligible, validate

# A repeated letter denotes one founder copy. The first assignment supplies
# the reference. The shared alternative has one copy present in all people.
PAIR = (("AB", "CD"), ("AB", "AC"))
TRIPLE = (("AB", "CD", "EF"), ("AB", "AC", "AD"), ("AB", "AC", "DE"),
          ("AB", "CD", "AE"), ("AB", "CD", "CE"), ("AB", "AC", "BD"),
          ("AC", "AB", "BD"), ("AC", "BD", "AB"), ("AB", "AC", "BC"))
KEY = "chrom start_cm end_cm comparison columns markers".split()
MODEL = KEY + "observed assignment common log_ratio".split()
DETAIL = ("observed first_bp last_bp gap_bp gap_left_bp gap_right_bp gap_cm "
          "shared alternative shared_log_ratio alternative_log_ratio difference").split()
CHECK = KEY + ["omit"] + DETAIL
FLANK = KEY + ["side", "split_bp"] + DETAIL


def family_states():
    """T is the transmitted copy, U and M the other parental and child copies."""
    for third in ("VW", "TV", "UV", "TU"):
        known = tuple(dict.fromkeys("TUM" + third))
        for fourth in ["XY", *(c + "X" for c in known), *map("".join, combinations(known, 2))]:
            yield "TU", "TM", third, fourth


FAMILY = tuple(family_states())


@lru_cache(maxsize=3)
def coefficients(states):
    """Count compatible draws by the number of distinct one and zero copies."""
    n = len(states[0])
    result = np.zeros((2**n, len(states), (n+1)**2))
    for j, state in enumerate(states):
        for sampled in product(*state):
            names = sorted(set(sampled))
            for pattern in product((0, 1), repeat=len(names)):
                value = dict(zip(names, pattern))
                code = sum(value[c] << i for i, c in enumerate(sampled))
                ones = sum(pattern)
                result[code, j, (n+1)*ones + len(names)-ones] += 1 / (2**n)
    result.flags.writeable = False
    return result


def _scores(states, calls, frequency):
    """Log ratios relative to independence, conditional on the first two roles for a family."""
    n = calls.shape[1]
    code = calls.astype(np.int64) @ (1 << np.arange(n))
    powers = np.column_stack([frequency**i * (1-frequency)**j
                              for i, j in product(range(n+1), repeat=2)])
    out = np.empty((len(calls), len(states)))
    for i, weights in enumerate(coefficients(states)):
        mask = code == i
        out[mask] = np.log(powers[mask] @ weights.T)
    return out - out[:, :1]


def _views(n, parent_child):
    for pair in combinations(range(n), 2):
        yield "pair", pair, PAIR
    for triple in combinations(range(n), 3):
        yield "triple", triple, TRIPLE
    if parent_child:
        yield "parent_child", (0, 1, 2, 3), FAMILY


def _window(window):
    chrom, lo, hi = window
    lo, hi = float(lo), float(hi)
    if (type(chrom) is not int or not 1 <= chrom <= 22 or not np.isfinite(hi)
            or not 0 <= lo < hi):
        raise ValueError("Expected an autosome and increasing finite cM bounds")
    return chrom, lo, hi


def _check(idx, totals, shared, names, bp, cm):
    if not len(idx):
        return dict.fromkeys(DETAIL, "NA") | dict(observed=0)
    a, b = [int(np.argmax(np.where(mask, totals, -np.inf))) for mask in (shared, ~shared)]
    gap = dict.fromkeys(("gap_bp", "gap_left_bp", "gap_right_bp", "gap_cm"), "NA")
    if len(idx) > 1:
        i = np.diff(bp[idx]).argmax()
        x, y = map(int, bp[idx[i:i+2]])
        gap = dict(gap_bp=y-x, gap_left_bp=x, gap_right_bp=y,
                   gap_cm=round(float(np.diff(cm[idx]).max()), 10))
    return dict(observed=len(idx), first_bp=int(bp[idx[0]]), last_bp=int(bp[idx[-1]]), **gap,
                shared=names[a], alternative=names[b],
                shared_log_ratio=round(float(totals[a]), 8),
                alternative_log_ratio=round(float(totals[b]), 8),
                difference=round(float(totals[a]-totals[b]), 8))


def compare(data, windows, *, parent_child=False, bounds=None, split_bp=None):
    """Score matched sets of markers within each view. Column indices are one-based."""
    validate(data, minimum=2)
    calls = data["calls"]
    n = calls.shape[1]
    if n > 4 or (parent_child and n != 4):
        raise ValueError("Expected two to four people, exactly four for the parent-child comparison")
    if "bp" not in data:
        raise ValueError("Local copy comparisons require physical positions (bp)")
    windows = list(map(_window, windows))
    if not windows or len(set(windows)) != len(windows):
        raise ValueError("Supply distinct chromosome windows")
    if split_bp is not None and (len(windows) != 1 or type(split_bp) is not int or split_bp < 1
                                 or (bounds is not None and not bounds[0] <= split_bp < bounds[1])):
        raise ValueError("Supply a positive split position in a single interval")
    cm, bp = data["cm"].astype(float), data["bp"].astype(np.int64)
    base = eligible(data["ones"], data["zeros"], calls)
    if bounds is not None:
        base &= (bp >= bounds[0]) & (bp <= bounds[1])
    rows, checks, sides = [], [], []
    for chrom, lo, hi in windows:
        selected = np.flatnonzero(base & (data["chrom"] == chrom) & (cm >= lo) & (cm < hi))
        for view, columns, states in _views(n, parent_child):
            shared = np.array([bool(set.intersection(*map(set, state))) for state in states])
            names = ["/".join(state) for state in states]
            observed = (calls[np.ix_(selected, columns)] < 2).all(axis=1)
            for tv, marker in enumerate(("ts", "tv")):
                ix = selected[observed & (data["tv"][selected] == tv)]
                key = dict(chrom=chrom, start_cm=lo, end_cm=hi, comparison=view,
                           columns=",".join(str(i+1) for i in columns), markers=marker)
                ones = data["ones"][ix].astype(float)
                f = (ones + .5) / (ones + data["zeros"][ix] + 1)
                scores = _scores(states, calls[np.ix_(ix, columns)], f)
                quarter = np.minimum(4, 1 + ((cm[ix] - lo)*4/(hi-lo)).astype(int))
                for omit in range(5):
                    keep = quarter != omit
                    idx = ix[keep]
                    totals = scores[keep].sum(axis=0)
                    checks.append(dict(**key, omit=omit, **_check(idx, totals, shared, names, bp, cm)))
                    if not omit and len(idx):
                        for name, common, score in zip(names, shared, totals, strict=True):
                            rows.append(dict(**key, observed=len(idx), assignment=name,
                                             common=int(common), log_ratio=round(float(score), 8)))
                if split_bp is not None:
                    for side, keep in (("left", bp[ix]<=split_bp), ("right", bp[ix]>split_bp)):
                        totals = scores[keep].sum(axis=0)
                        sides.append(dict(**key, side=side, split_bp=split_bp,
                                          **_check(ix[keep], totals, shared, names, bp, cm)))
    tables = {"assignments": (rows, MODEL), "checks": (checks, CHECK)}
    if split_bp is not None:
        tables["flanks"] = sides, FLANK
    return tables
