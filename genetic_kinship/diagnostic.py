"""Apply the registered simple-path model to a supplied family, without a truth label."""
import numpy as np

from . import pathmodel as model
from .inference import TOL, winners
from .markers import audit, select
from .model import transitions

MARGIN = 2.


def windows(size, start):
    """All contiguous subpaths containing the target trio, including the full path."""
    if not isinstance(start, (int, np.integer)) or not 3 <= size <= 6 or not 0 <= start <= size - 3:
        raise ValueError("Trio outside the supplied path")
    for n in range(3, size + 1):
        for left in range(max(0, start + 3 - n), min(size - n, start) + 1):
            yield n, left


def likelihoods(fn, data, calls, idx, *, kernel=None):
    """Tabulate only 24 frequency pairs at a time, then recurse in genomic order."""
    if kernel is None:
        kernel = model.kernel(calls.shape[1])
    chrom = np.ascontiguousarray(data["chrom"][idx], np.int32)
    switches = transitions(chrom, data["cm"][idx])
    obs = calls[idx]
    refs = np.column_stack((data["ones"][idx], data["zeros"][idx]))
    if (obs.shape != (len(chrom), kernel.n) or not np.isin(obs, (0, 1, 2)).all()
            or chrom.min() < 1 or chrom.max() > 22 or np.any(refs < 2)
            or np.any(refs.sum(axis=1) < 14)):
        raise ValueError("Invalid family likelihood inputs")
    patterns = obs.astype(np.int32) @ kernel.powers
    pairs, group = np.unique(refs, axis=0, return_inverse=True)
    group = group.ravel()
    order = np.argsort(group)
    # Each marker needs one of up to 729 patterns. Discard all other rows
    # before moving to the next batch, keeping adjacent transmissions intact.
    emit = np.empty((len(chrom), len(kernel.weights)))
    ends = np.cumsum(np.bincount(group))
    begin = 0
    for i in range(0, len(pairs), 24):
        batch = pairs[i:i+24]
        stop = ends[i+len(batch)-1]
        sites = order[begin:stop]
        emit[sites] = kernel.lookup(*batch.T)[group[sites]-i, patterns[sites]]
        begin = stop
    scores = np.zeros((len(kernel.paths), 22))
    fn(len(chrom), len(kernel.paths), len(kernel.weights), kernel.start, kernel.index,
       emit, switches, chrom, scores)
    if not np.isfinite(scores).all():
        raise ArithmeticError("Nonfinite family likelihood")
    return scores


def fit_view(fn, data, idx, start, n, left):
    """Use one full-family map at every size. Never add overlapping subpath scores."""
    if (n, left) not in windows(data["calls"].shape[1], start):
        raise ValueError("The window must contain the target trio")
    calls = data["calls"][:, left:left+n]
    observed = calls[idx] < 2
    usable = observed.sum(axis=1) >= 2
    counts = observed[usable].sum(axis=0)
    stats = dict(sites=len(idx), informative=int(usable.sum()), fewest_calls=int(counts.min()))
    if not counts.all():
        return dict(**stats, top="none", retained="none", status="insufficient_data"), []
    values = likelihoods(fn, data, calls, idx)
    totals = values.sum(axis=1)
    routes = model.routes(totals, start-left, n)
    top = winners(routes)
    retained = winners(routes, MARGIN)
    result = dict(**stats, top=",".join(top), retained=",".join(retained), status="review_only")
    present = set(data["chrom"][idx[usable]])
    details = []
    for h, total, row in zip(model.paths(n), totals, values, strict=True):
        parents = ",".join(f"{p}>{x}" for x, pp in h.pedigree for p in pp)
        loss = max(routes.values()) - total
        details.append(dict(model=h.name, route=h.route(start-left), parents=parents,
                            log_ratio=round(float(total), 8), loss=round(float(loss), 8),
                            retained=int(loss <= MARGIN),
                            **{f"chr{i}": round(float(v), 10) if i in present else "NA"
                               for i, v in enumerate(row, 1)}))
    return result, details


def path_tables(tmp, data, start):
    maps = select(data)
    fn = model.engine(tmp)
    summaries, histories = [], []
    for n, left in windows(data["calls"].shape[1], start):
        for markers, idx in maps.items():
            key = dict(n=n, left=left, markers=markers)
            summary, rows = fit_view(fn, data, idx, start, n, left)
            summaries.append(dict(**key, **summary))
            histories.extend(dict(**key, **r) for r in rows)
    fields = ["n", "left", "markers", "model", "route", "parents", "log_ratio", "loss", "retained",
              *[f"chr{i}" for i in range(1, 23)]]
    return {"path_markers": ([dict(**audit(data, maps), margin=MARGIN,
                                   tie_tolerance=TOL)], None),
            "path_assessment": (summaries, None), "path_histories": (histories, fields)}
