"""Label-blind population background estimation on three disjoint chromosome folds."""
from dataclasses import dataclass
import numpy as np
from scipy.linalg import eigh
from scipy.linalg.blas import dsymv
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh
from scipy.sparse.csgraph import connected_components

from .hierarchy_kernels import kernels, threads

MIN_SUPPORT = 6
MAX_DEPTH = 6
MIN_GAIN = 0.01
MAX_PASSES = 6
DENSE_LIMIT = 1024


def row_blocks(n):
    """Keep elementwise scratch arrays small, with all columns in each sum."""
    rows = max(1, (1 << 19) // n)
    for start in range(0, n, rows):
        yield slice(start, min(start+rows, n))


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
    limit = np.empty(len(value))
    for sl in row_blocks(len(value)):
        nearest = np.where(weight[sl] > 0, value[sl], np.inf)
        nearest.partition((1, 7), axis=1)
        limit[sl] = np.median(nearest[:, 2:8], axis=1)
    limit[~np.isfinite(limit)] = 0
    return np.minimum.outer(limit, limit)


def fit(value, weight, membership=None, steps=9):
    """Robust alternating row effects and symmetric soft block interactions."""
    den = np.maximum(weight.sum(axis=1), 1.)
    base = np.multiply(weight, value)
    base.fill(base.sum() / max(1., weight.sum()))
    blocks = membership is not None and membership.shape[1] > 1
    if blocks:
        block_weight = np.maximum(membership.T @ weight @ membership, 1.)
    native = kernels(value, weight)
    workers = threads()
    work = np.empty_like(base)
    for turn in range(steps):
        bound = .12 if turn < 2 else .06
        if native:
            native.residual(len(value), value, weight, base, work, bound, workers)
        else:
            np.subtract(value, base, out=work)
            np.clip(work, -bound, bound, out=work)
            work *= weight
        offset = work.sum(axis=1) / den
        if native:
            native.update(len(value), value, weight, base, work, offset, blocks, workers)
        else:
            np.add(offset[:, None], offset[None, :], out=work)
            work *= .65
            base += work
            if blocks:
                np.subtract(value, base, out=work)
                np.clip(work, -.12, .12, out=work)
                work *= weight
        if blocks:
            change = (membership.T @ work @ membership) / block_weight
            np.matmul(membership @ change, membership.T, out=work)
            base += work
    return np.clip(base, .35, 1.8, out=base)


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


def leading(matrix):
    """Largest algebraic eigenpair, using the lower triangle just as eigh does."""
    n = len(matrix)
    if n > DENSE_LIMIT:
        # The transposed C array exposes the same triangle to Fortran BLAS
        # without a copy. A fixed start makes repeated fits reproducible.
        op = LinearOperator(matrix.shape, matvec=lambda x: dsymv(1., matrix.T, x), dtype=float)
        start = np.random.default_rng(0).standard_normal(n)
        try:
            values, vectors = eigsh(op, k=2, which="LA", v0=start, tol=0, maxiter=20)
            top, vector = values[-1], vectors[:, -1]
            error = np.linalg.norm(op @ vector - top*vector)
            # Near ties have poorly determined axes. Use the direct solver
            # there, and whenever the iteration fails to converge reliably.
            if top-values[0] > max(1e-10, 1e6*error) and error <= 1e-13:
                return top, vector
        except ArpackError:
            pass
    values, vectors = eigh(matrix, subset_by_index=(n-1, n-1))
    return values[0], vectors[:, 0]


def _project(value, weight, indices, votes):
    """Compute a mean for every profile, in the original peer order."""
    if (indices.ndim != 1 or indices.dtype.kind not in "iu" or votes.shape != indices.shape
            or len(indices) > len(value) or np.any(indices < 0) or np.any(indices >= len(value))):
        raise ValueError("Invalid projection peers")
    total, support = np.empty((2, len(value)))
    native = kernels(value, weight)
    if native:
        native.project(len(value), len(indices), np.ascontiguousarray(indices, np.int64),
                       np.ascontiguousarray(votes, float), value, weight, total, support, threads())
    else:
        # Take contiguous rows in small batches. Column-major sums retain
        # the order of the original advanced-indexed peer arrays.
        for start in range(0, len(value)-1, 32):
            stop = start+32
            sl = slice(start, stop+1 if stop == len(value)-1 else stop)
            w = np.take(weight[sl], indices, axis=1)
            w *= votes
            v = np.take(value[sl], indices, axis=1)
            v *= w
            support[sl] = np.asfortranarray(w).sum(axis=1)
            total[sl] = np.asfortranarray(v).sum(axis=1)
    return total / np.maximum(1e-12, support), support


def _affinity(value, weight):
    a = fit(value, weight, steps=6)
    a -= value
    return np.clip(a, -.12, .12, out=a)


def _split(core, votes, d, wt, v, wv, entry):
    """Return a split or its stopping reason. Release node arrays before descending."""
    part = np.ix_(core, core)
    person_w = votes[core]
    q = wv[part]
    if np.count_nonzero(q) < 2*MIN_SUPPORT**2:
        return "insufficient_validation"
    w = wt[part]
    for sl in row_blocks(len(core)):
        pair_w = person_w[sl, None] * person_w
        w[sl] *= pair_w
        q[sl] *= pair_w
    # Remove site-independent individual shifts. Bound the influence of an
    # extreme dyad before extracting the leading axis of allele sharing.
    affinity = _affinity(d[part], w)
    spread = np.sqrt(np.maximum(w.sum(axis=1), 1.))
    matrix = w*affinity
    for sl in row_blocks(len(core)):
        matrix[sl] /= spread[sl, None]*spread
    eigen, vector = leading(matrix)
    del matrix
    if eigen <= 1e-9:
        return "no_signal"
    axis = vector / spread
    if axis[np.argmax(abs(axis))] < 0:
        axis *= -1
    axis /= np.sqrt(np.average(axis**2, weights=person_w))
    centers = two_means(axis, person_w)
    if centers is None:
        return "no_contrast"
    lo, hi = centers
    right = axis >= (lo+hi)/2
    entry.update(left=int((~right).sum()), right=int(right.sum()))
    if min(person_w[right].sum(), person_w[~right].sum()) < MIN_SUPPORT - 1e-8:
        return "small_branch"

    # A contrast estimated on training chromosomes must predict independent
    # validation differences, including their direction and magnitude.
    score = np.clip((axis-lo)/(hi-lo), 0., 1.)
    centered = score - np.average(score, weights=person_w)
    contrast = np.outer(centered, centered)
    for sl in row_blocks(len(core)):
        affinity[sl] *= w[sl]*contrast[sl]
        w[sl] *= contrast[sl]**2
    amplitude = max(0., affinity.sum() / max(1e-12, w.sum()))
    del w, affinity
    target = _affinity(v[part], q)
    for sl in row_blocks(len(core)):
        contrast[sl] *= amplitude
        contrast[sl] -= target[sl]
        contrast[sl] **= 2
        contrast[sl] *= q[sl]
        target[sl] **= 2
        target[sl] *= q[sl]
    loss = target.sum()
    gain = 1 - contrast.sum()/max(loss, 1e-15)
    del contrast, target, q
    entry["gain"] = round(float(gain), 7)
    if loss < 1e-12 or gain < MIN_GAIN:
        return "no_validation_gain"

    # Other branches receive only their residual membership at this node.
    left, nl = _project(d, wt, core[~right], person_w[~right])
    other, nr = _project(d, wt, core[right], person_w[right])
    delta = left - other
    left_mean = np.average(delta[core[~right]], weights=person_w[~right])
    right_mean = np.average(delta[core[right]], weights=person_w[right])
    if right_mean-left_mean < 1e-9:
        return "indistinct_centers"
    fraction = np.clip((delta-left_mean)/(right_mean-left_mean), 0., 1.)
    fraction[(nr < 2) | (nl < 2)] = np.average(score, weights=person_w)
    fraction[core] = score
    return right, fraction


def discover(train, valid, mask, votes):
    """Infer and validate one tree. No scoring-chromosome or geographic input."""
    d, wt = ratio(train)
    v, wv = ratio(valid)
    wt[mask] = 0
    wv[mask] = 0
    leaves, paths, trace = [], [], []
    pending = [(np.arange(len(votes)), np.ones(len(votes)), "R")]
    while pending:
        indices, mass, path = pending.pop()
        entry = dict(path=path, n=len(indices), effective=round(votes[indices].sum(), 3),
                     left=0, right=0, gain=0., decision="split")
        trace.append(entry)
        if len(path)-1 >= MAX_DEPTH:
            decision = "depth_limit"
        else:
            # Sparse people may be projected, but cannot define a split.
            support = (wt[np.ix_(indices, indices)] > 0) @ votes[indices]
            core = indices[support >= MIN_SUPPORT]
            decision = ("insufficient_support" if votes[core].sum() < 2*MIN_SUPPORT else
                        _split(core, votes, d, wt, v, wv, entry))
        if isinstance(decision, str):
            entry["decision"] = decision
            leaves.append(mass)
            paths.append(path)
        else:
            # Visit the left child first. Hard membership only directs the
            # traversal. The fitted background always uses fractional mass.
            right, fraction = decision
            pending.append((core[right], mass * fraction, path+"1"))
            pending.append((core[~right], mass * (1-fraction), path+"0"))
    return Hierarchy(np.column_stack(leaves), paths, trace)


def residual_scale(value, pred, weight, expected, membership):
    """Estimate excess dispersion, shrinking sparse block pairs to the global estimate."""
    # Clipped second moments reduce the influence of any remaining close relatives.
    wt, excess = np.empty_like(weight), np.empty_like(weight)
    for sl in row_blocks(len(value)):
        delta = (value[sl] - pred[sl]) / pred[sl]
        variance = .7 / np.maximum(expected[sl] * pred[sl], 1)
        wt[sl] = weight[sl] * (weight[sl] >= .25)
        excess[sl] = (np.minimum(delta**2, .10**2) - variance)*wt[sl]
    # Apply the sampling correction after averaging. Per-pair truncation
    # would inflate the variance under sampling noise alone.
    pooled = max(0., excess.sum() / max(wt.sum(), 1))
    amount = membership.T @ wt @ membership
    local = (membership.T @ excess @ membership + 40*pooled) / (amount + 40)
    result = membership @ local @ membership.T
    return np.maximum(0.006**2, result, out=result)


def _weights(raw, votes, within):
    weight = np.empty_like(raw)
    for sl in row_blocks(len(raw)):
        weight[sl] = np.where(within[sl], 0., raw[sl]*(votes[sl, None]*votes))
    return weight


def learn(train, validate):
    """One rotation. Return the fit and diagnostics without looking at the test fold."""
    data = train[0] + validate[0]
    d, w = ratio(data)
    near = neighbor_limit(d, w)
    sigma = np.sqrt(.7 / np.maximum(1., data[2]))
    mask = np.empty(w.shape, bool)
    for sl in row_blocks(len(w)):
        mask[sl] = (w[sl] > 0) & (near[sl]-d[sl] > np.maximum(.105*near[sl], 3.5*sigma[sl]))
    iterations = []
    for step in range(1, MAX_PASSES+1):
        votes, family = family_weights(mask)
        within = family[:, None] == family[None, :]
        tree = discover(train[0], validate[0], within, votes)
        weights = _weights(w, votes, within)
        base = fit(d, weights, tree.membership)
        additional = np.empty_like(mask)
        for sl in row_blocks(len(w)):
            additional[sl] = ((w[sl] > 0) & ~within[sl] & (d[sl] < .935*near[sl]) &
                              (base[sl]-d[sl] > np.maximum(.09*base[sl], 4*sigma[sl])))
        iterations.append(dict(step=step, masked_edges=int(mask.sum()//2),
                               components=len(set(family)), leaves=len(tree.paths),
                               added=int(additional.sum()//2)))
        if not additional.any() or step == MAX_PASSES:
            break
        mask |= additional
        del weights, base
    changing = additional.any(axis=1)
    del w, near, sigma, mask, additional

    # Reuse the final all-marker fit. Create the transversion sums only
    # after releasing its working arrays.
    models = []
    for mode in range(2):
        if mode:
            data = train[mode] + validate[mode]
            d, raw = ratio(data)
            weights = _weights(raw, votes, within)
            del raw
            base = fit(d, weights, tree.membership)
        flat = fit(d, weights)
        variance = residual_scale(d, base, weights, data[2], tree.membership)
        peer_count = (weights > 0) @ votes
        flat_variance = (variance if len(tree.paths) == 1 else
                         residual_scale(d, flat, weights, data[2], np.ones((len(d), 1))))
        models.append((base, flat, variance, peer_count, flat_variance))
        del d, data, weights
    return tree, iterations, models, family, changing
