"""Label-blind population background estimation on three disjoint chromosome folds."""
from dataclasses import dataclass
import numpy as np
from scipy.linalg import eigh
from scipy.sparse.csgraph import connected_components

MIN_SUPPORT = 6
MAX_DEPTH = 6
MIN_GAIN = 0.01
MAX_PASSES = 6


def ratio(stat):
    """A zero weight, not a zero distance, represents missing evidence."""
    n, mis, expected = stat
    value = np.divide(mis, expected, out=np.ones_like(mis, dtype=float), where=expected > 0)
    weight = np.where(n >= 400, np.minimum(n / 6000., 1.), 0.).astype(float)
    np.fill_diagonal(weight, 0)
    return value, weight


def family_weights(mask):
    _, family = connected_components(mask, directed=False)
    return 1. / np.bincount(family)[family], family


def neighbor_limit(value, weight):
    # The third through eighth closest peers are less sensitive to a single close pair.
    nearest = np.partition(np.where(weight > 0, value, np.inf), (1, 7), axis=1)[:, 2:8]
    limit = np.median(nearest, axis=1)
    limit[~np.isfinite(limit)] = 0
    return np.minimum.outer(limit, limit)


def fit(value, weight, membership=None, steps=9):
    """Robust alternating row effects and symmetric soft block interactions."""
    den = weight.sum(axis=1)
    base = np.full_like(value, np.sum(weight*value) / max(1., weight.sum()))
    blocks = membership is not None and membership.shape[1] > 1
    if blocks:
        block_weight = membership.T @ weight @ membership
    for turn in range(steps):
        r = value - base
        wr = weight * np.clip(r, -0.12 if turn < 2 else -0.06, 0.12 if turn < 2 else 0.06)
        offset = wr.sum(axis=1) / np.maximum(den, 1.)
        base += 0.65 * (offset[:, None] + offset[None, :])
        if blocks:
            wr = weight * np.clip(value-base, -0.12, 0.12)
            change = (membership.T @ wr @ membership) / np.maximum(block_weight, 1.)
            base += membership @ change @ membership.T
    return np.clip(base, .35, 1.8)


def two_means(x, w):
    """Optimal weighted one-dimensional two-means with deterministic ties."""
    order = np.argsort(x, kind="stable")
    a, b = np.cumsum(w[order]), np.cumsum((x*w)[order])
    usable = np.diff(x[order]) > 1e-10
    if not usable.any():
        return None
    loss_reduction = b[:-1]**2/a[:-1] + (b[-1]-b[:-1])**2/np.maximum(a[-1]-a[:-1], 1e-10)
    k = np.argmax(np.where(usable, loss_reduction, -np.inf))
    return b[k]/a[k], (b[-1]-b[k])/(a[-1]-a[k])


@dataclass
class Hierarchy:
    membership: np.ndarray
    paths: list
    trace: list


def discover(train, valid, mask, votes):
    """Infer and validate one tree. No scoring-chromosome or geographic input."""
    d, wt = ratio(train)
    v, wv = ratio(valid)
    wt[mask] = 0
    wv[mask] = 0
    leaves, paths, trace = [], [], []

    def node(indices, mass, path):
        def leaf(reason):
            entry["decision"] = reason
            leaves.append(mass)
            paths.append(path)

        entry = dict(path=path, n=len(indices), effective=round(votes[indices].sum(), 3),
                     left=0, right=0, gain=0., decision="split")
        trace.append(entry)
        if len(path)-1 >= MAX_DEPTH:
            return leaf("depth_limit")
        # Sparse people may be projected, but cannot define a population split.
        support = (wt[np.ix_(indices, indices)] > 0) @ votes[indices]
        core = indices[support >= MIN_SUPPORT]
        if votes[core].sum() < 2*MIN_SUPPORT:
            return leaf("insufficient_support")
        part = np.ix_(core, core)
        person_w = votes[core]
        pair_w = np.outer(person_w, person_w)
        w = wt[part] * pair_w
        q = wv[part] * pair_w
        if np.count_nonzero(q) < 2*MIN_SUPPORT**2:
            return leaf("insufficient_validation")
        # Remove site-independent individual shifts. Bound the influence of an
        # extreme dyad before extracting the leading axis of allele sharing.
        affinity = np.clip(fit(d[part], w, steps=6) - d[part], -.12, .12)
        spread = np.sqrt(np.maximum(w.sum(axis=1), 1.))
        matrix = w*affinity / np.outer(spread, spread)
        eigen, vec = eigh(matrix, subset_by_index=(len(core)-1, len(core)-1))
        if eigen[0] <= 1e-9:
            return leaf("no_signal")
        axis = vec[:, 0] / spread
        if axis[np.argmax(abs(axis))] < 0:
            axis *= -1
        axis /= np.sqrt(np.average(axis**2, weights=person_w))
        centers = two_means(axis, person_w)
        if centers is None:
            return leaf("no_contrast")
        lo, hi = centers
        right = axis >= (lo+hi)/2
        entry.update(left=int((~right).sum()), right=int(right.sum()))
        if min(person_w[right].sum(), person_w[~right].sum()) < MIN_SUPPORT - 1e-8:
            return leaf("small_branch")

        # A contrast estimated on training chromosomes must predict independent
        # validation differences, including their direction and magnitude.
        score = np.clip((axis-lo)/(hi-lo), 0., 1.)
        centered = score - np.average(score, weights=person_w)
        contrast = np.outer(centered, centered)
        amplitude = max(0., np.sum(w*contrast*affinity) / max(1e-12, np.sum(w*contrast**2)))
        target = np.clip(fit(v[part], q, steps=6) - v[part], -.12, .12)
        loss = np.sum(q*target**2)
        gain = 1 - np.sum(q*(target-amplitude*contrast)**2)/max(loss, 1e-15)
        entry["gain"] = round(float(gain), 7)
        if loss < 1e-12 or gain < MIN_GAIN:
            return leaf("no_validation_gain")

        # Project everyone through the same two groups. Other branches receive
        # only their residual membership at this node. Preserve uncertain mass.
        peer_w = wt[:, core] * person_w
        aligned = d[:, core]
        def mean_to(group):
            weights = peer_w[:, group]
            return (weights * aligned[:, group]).sum(axis=1) / np.maximum(1e-12, weights.sum(axis=1))

        delta = mean_to(~right) - mean_to(right)
        left_mean = np.average(delta[core[~right]], weights=person_w[~right])
        right_mean = np.average(delta[core[right]], weights=person_w[right])
        if right_mean-left_mean < 1e-9:
            return leaf("indistinct_centers")
        fraction = np.clip((delta-left_mean)/(right_mean-left_mean), 0., 1.)
        weak = (peer_w[:, right].sum(axis=1) < 2) | (peer_w[:, ~right].sum(axis=1) < 2)
        fraction[weak] = np.average(score, weights=person_w)
        fraction[core] = score
        # Hard membership directs recursion only. The background always uses
        # the fractional leaf memberships, including for mixed individuals.
        node(core[~right], mass * (1-fraction), path+"0")
        node(core[right], mass * fraction, path+"1")

    node(np.arange(len(votes)), np.ones(len(votes)), "R")
    return Hierarchy(np.column_stack(leaves), paths, trace)


def residual_scale(value, pred, weight, expected, membership):
    """Estimate excess dispersion, shrinking sparse block pairs to the global estimate."""
    # Clipped second moments reduce the influence of any remaining close relatives.
    delta = (value - pred) / pred
    variance = .7 / np.maximum(expected * pred, 1)
    high = weight >= .25
    # Calculate the sampling correction after averaging. A per-pair truncation
    # would inflate the variance when all differences are sampling noise.
    excess = np.minimum(delta**2, .10**2) - variance
    wt = weight * high
    pooled = max(0., np.sum(excess*wt) / max(wt.sum(), 1))
    amount = membership.T @ wt @ membership
    local = (membership.T @ (excess*wt) @ membership + 40*pooled) / (amount + 40)
    return np.maximum(0.006**2, membership @ local @ membership.T)


def learn(train, validate):
    """One rotation. Return the fit and diagnostics without looking at the test fold."""
    combined = train + validate
    d, w = ratio(combined[0])
    near = neighbor_limit(d, w)
    sigma = np.sqrt(.7 / np.maximum(1., combined[0, 2]))
    mask = (w > 0) & (near - d > np.maximum(.105*near, 3.5*sigma))
    iterations = []
    for step in range(1, MAX_PASSES+1):
        votes, family = family_weights(mask)
        within = family[:, None] == family[None, :]
        tree = discover(train[0], validate[0], within, votes)
        weight = np.where(within, 0., w*np.outer(votes, votes))
        pred = fit(d, weight, tree.membership)
        additional = (w > 0) & ~within & (d < .935*near) & (pred-d > np.maximum(.09*pred, 4*sigma))
        iterations.append(dict(step=step, masked_edges=int(mask.sum()//2),
                               components=len(set(family)), leaves=len(tree.paths),
                               added=int(additional.sum()//2)))
        if not additional.any() or step == MAX_PASSES:
            break
        mask |= additional
    models = []
    for mode, data in enumerate(combined):
        value, raw = ratio(data)
        weights = np.where(within, 0., raw*np.outer(votes, votes))
        base = fit(value, weights, tree.membership) if mode else pred
        flat = fit(value, weights)
        variance = residual_scale(value, base, weights, data[2], tree.membership)
        peer_count = ((weights > 0) @ votes)
        flat_variance = (variance if len(tree.paths) == 1 else
                         residual_scale(value, flat, weights, data[2], np.ones((len(d), 1))))
        models.append((base, flat, variance, peer_count, flat_variance))
    return tree, iterations, models, family, additional.any(axis=1)
