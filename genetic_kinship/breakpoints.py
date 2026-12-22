"""Local evidence for partner changes. Scores describe hypotheses, never crossover calls."""
from functools import lru_cache
from itertools import combinations
import math

import numpy as np

from .copies import TRIPLE, _window, coefficients
from .markers import eligible, validate

KEY = "columns selection error".split()
MODELS = KEY + (" model direction assignments cuts first_cm last_cm first_low_cm first_high_cm"
                " last_low_cm last_high_cm middle_ts middle_tv ts_log_ratio tv_log_ratio"
                " ts_penalized tv_penalized ts_loss tv_loss").split()
REVIEW = KEY + (" ts tv gap_cm gap_start_cm gap_end_cm gap_ts_cm gap_tv_cm"
                " low_cost first_fit high_cost lead tv_margin status parental_origin").split()
PROFILE = "columns start_cm end_cm markers observed left_only right_only common opposite".split()
STEP = .25
COST = 4
NA = "NA"
NAMES = ["/".join(s) for s in TRIPLE]


def _input(data, window):
    validate(data)
    if "bp" not in data or data["calls"].shape[1] not in (3, 4):
        raise ValueError("Supply physical positions and three or four people")
    return _window(window)


@lru_cache(maxsize=16)
def _weights(states, error):
    """Marginalize independent symmetric call errors over each true pattern."""
    weights = coefficients(states)
    if not error:
        return weights
    n = len(states[0])
    patterns = range(1 << n)
    distances = np.array([[(a ^ b).bit_count() for b in patterns] for a in patterns])
    kernel = error**distances * (1-error)**(n-distances)
    return np.einsum("ab,bsc->asc", kernel, weights)


def _scores(states, data, ix, columns, error):
    calls = data["calls"][np.ix_(ix, columns)]
    n = len(columns)
    code = calls.astype(int) @ (1 << np.arange(n))
    ones = data["ones"][ix].astype(float)
    f = (ones+.5)/(ones+data["zeros"][ix]+1)
    powers = np.stack([f**i*(1-f)**j for i in range(n+1) for j in range(n+1)])
    weights = _weights(states, error)
    probs = np.empty((len(ix), len(states)))
    for pattern, matrix in enumerate(weights):
        mask = code == pattern
        probs[mask] = (matrix @ powers[:, mask]).T
    return np.log(probs/probs[:, :1])


def _selections(ix, position):
    """Retain a common set for each fit. Never add or change observations."""
    yield "full", 0., ix
    yield "full", .01, ix
    yield "alternate", 0., ix[::2]
    spaced = []
    for i in ix:
        if not spaced or position[i]-position[spaced[-1]] >= .02-1e-9:
            spaced.append(i)
    yield "spaced", 0., np.array(spaced, dtype=int)


def _gap(pos, lo, hi):
    edges = np.r_[lo, pos, hi]
    widths = np.diff(edges)
    j = widths.argmax()
    return float(widths[j]), float(edges[j]), float(edges[j+1])


def _prefix(scores, pos, cuts):
    values = np.vstack((np.zeros(scores.shape[1]), scores.cumsum(axis=0)))
    return values[np.searchsorted(pos, cuts)], values[-1]


def _shapes():
    for i in range(len(TRIPLE)):
        yield "continuous" if i else "none", "constant", (i,)
    for a, b, direction in ((2, 3, "forward"), (3, 2, "reverse")):
        yield "switch", direction, (a, b)
        for name, middle in (("gap", 0), ("overlap", 1), ("opposite", 5)):
            yield name, direction, (a, middle, b)
            # A continuing partner can span the entire window. Do not force an
            # exclusive outer flank on both sides when one transition suffices.
            yield name+"_start", direction, (a, middle)
            yield name+"_end", direction, (middle, b)


def _fit(path, ts, tv):
    """Transition optimum and profiles, then transversion score at those same cuts."""
    a, b = path[:2]
    prefix, total = ts
    x = prefix[:, a] - prefix[:, b]
    if len(path) == 2:
        left = right = x
        i = j = x.argmax()
    else:
        # A half-cM middle requires two grid steps. Profile each cut over the other.
        y = prefix[:, b] - prefix[:, path[2]]
        left = np.r_[x[:-2]+np.maximum.accumulate(y[2:][::-1])[::-1], -np.inf, -np.inf]
        right = np.r_[-np.inf, -np.inf, y[2:]+np.maximum.accumulate(x[:-2])]
        j = right.argmax()
        i = x[:j-1].argmax()

    def support(profile):
        near = np.flatnonzero(profile >= profile.max()-2-1e-10)
        return near[0], near[-1]

    held, background = tv
    other = background[path[-1]] + held[i, a] - held[i, b]
    if len(path) == 3:
        other += held[j, b] - held[j, path[2]]
    return (i, j, *support(left), *support(right)), total[path[-1]]+right[j], other


def _display(x):
    return round(float(x), 8)


def _evaluate(key, lo, hi, scores, pos, tv, rows):
    ts, vs = pos[~tv], pos[tv]
    width, start, end = _gap(pos, lo, hi)
    info = dict(**key, ts=len(ts), tv=len(vs), gap_cm=_display(width),
                gap_start_cm=_display(start), gap_end_cm=_display(end),
                gap_ts_cm=_display(_gap(ts, lo, hi)[0]), gap_tv_cm=_display(_gap(vs, lo, hi)[0]),
                parental_origin="unidentified")
    cuts = lo+4+STEP*np.arange(max(0, math.floor((hi-lo-8)/STEP+1e-9)+1))
    coverage = len(ts) > 0 and len(vs) > 0 and width <= 2+1e-10
    if len(cuts) < 3 or not len(ts):
        return dict(**info, low_cost=NA, first_fit=NA, high_cost=NA, lead=NA, tv_margin=NA,
                    status="insufficient_span" if len(cuts) < 3 else "insufficient_evidence")
    train, held = _prefix(scores[~tv], ts, cuts), _prefix(scores[tv], vs, cuts)
    fits = []
    for model, direction, path in _shapes():
        n = len(path)-1
        coords, middle = [NA]*6, [NA]*2
        if n:
            indices, x, y = _fit(path, train, held)
            if coverage:
                coords = [_display(cuts[k]) for k in indices]
            if n == 2:
                first, last = cuts[list(indices[:2])]
                middle = [int(((m >= first) & (m < last)).sum()) for m in (ts, vs)]
        else:
            x, y = train[1][path[0]], held[1][path[0]]
        fits.append((model, direction, path, n, x, y, coords, middle))
    penalties = np.array([r[3] for r in fits])
    base = np.array([r[4] for r in fits])
    check = np.array([r[5] for r in fits])-COST*penalties
    values = base-COST*penalties
    for k, (model, direction, path, n, x, y, coords, mid) in enumerate(fits):
        fields = dict(zip(MODELS[7:13], coords, strict=True))
        rows.append(dict(**key, model=model, direction=direction,
                         assignments=">".join(NAMES[a] for a in path), cuts=n, **fields,
                         middle_ts=mid[0], middle_tv=mid[1], ts_log_ratio=_display(x),
                         tv_log_ratio=_display(y) if len(vs) else NA,
                         ts_penalized=_display(values[k]), tv_penalized=_display(check[k]) if len(vs) else NA,
                         ts_loss=_display(values.max()-values[k]),
                         tv_loss=_display(check.max()-check[k]) if len(vs) else NA))

    def top(cost):
        v = base-cost*penalties
        best = np.flatnonzero(v >= v.max()-1e-8)
        if len(best) > 1:
            return "tie"
        model, direction, path = fits[best[0]][:3]
        return model+"/"+(NAMES[path[0]] if direction == "constant" else direction)

    low, best, high = map(top, (2, COST, 8))
    winner = values.argmax()
    lead = values[winner]-np.delete(values, winner).max()
    margin = check[winner]-np.delete(check, winner).max()
    if not coverage:
        status = "insufficient_evidence"
    elif lead < 2 or low != best or high != best:
        status = "competing_models"
    elif margin <= 1e-8:
        status = "marker_disagreement"
    else:
        status = "review_only"
    return dict(**info, low_cost=low, first_fit=best, high_cost=high, lead=_display(lead),
                tv_margin=_display(margin) if len(vs) and best != "tie" else NA, status=status)


def _profile(columns, lo, hi, pos, scores, tv):
    for name, keep in (("ts", ~tv), ("tv", tv)):
        x = pos[keep]
        edges = np.r_[lo+.5*np.arange(math.ceil((hi-lo)*2)), hi]
        prefix, _ = _prefix(scores[keep], x, edges)
        counts = np.diff(np.searchsorted(x, edges))
        for i, row in enumerate(np.diff(prefix, axis=0)):
            scores_here = [_display(row[k]) if counts[i] else NA for k in (2, 3, 1, 5)]
            yield dict(columns=columns, start_cm=_display(edges[i]), end_cm=_display(edges[i+1]),
                       markers=name, observed=int(counts[i]), **dict(zip(PROFILE[-4:], scores_here)))


def compare(data, window, *, bounds=None):
    """Use the first column as focal and compare each pair of the remaining partners."""
    chrom, lo, hi = _input(data, window)
    if hi-lo > 1000:
        raise ValueError("Supply a local window of at most 1,000 cM")
    calls, cm = data["calls"], data["cm"].astype(float)
    keep = ((data["chrom"] == chrom) & (cm >= lo) & (cm < hi)
            & eligible(data["ones"], data["zeros"], calls))
    if bounds is not None:
        keep &= (data["bp"] >= bounds[0]) & (data["bp"] <= bounds[1])
    review, models, profile = [], [], []
    for a, b in combinations(range(1, calls.shape[1]), 2):
        cols = (0, a, b)
        label = ",".join(str(c+1) for c in cols)
        ix = np.flatnonzero(keep & (calls[:, cols] < 2).all(axis=1))
        for selection, error, subset in _selections(ix, cm):
            key = dict(columns=label, selection=selection, error=error)
            scores = _scores(TRIPLE, data, subset, cols, error)
            pos, tv = cm[subset], data["tv"][subset]
            review.append(_evaluate(key, lo, hi, scores, pos, tv, models))
            if selection == "full" and not error:
                profile.extend(_profile(label, lo, hi, pos, scores, tv))
    return {"review": (review, REVIEW), "models": (models, MODELS), "profile": (profile, PROFILE)}
