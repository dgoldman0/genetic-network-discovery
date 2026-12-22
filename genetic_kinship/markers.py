"""Prepare single-allele observations before spacing either pedigree marker set."""
from hashlib import sha256

import numpy as np

from .inference import Observations, compare, winners
from .model import probabilities, transitions

SPACING_CM = 0.05
FIELDS = ("chrom", "cm", "ones", "zeros", "calls", "tv")


def eligible(ones, zeros, calls):
    return ((ones >= 2) & (zeros >= 2) & (ones.astype(float) + zeros >= 14)
            & ((calls < 2).sum(axis=1) >= 2))


def validate(data, *, minimum=3):
    chrom, cm, ones, zeros, calls, tv = (data[k] for k in FIELDS)
    if (chrom.ndim != 1 or any(x.shape != chrom.shape for x in (cm, ones, zeros, tv))
            or calls.ndim != 2 or calls.shape[0] != chrom.size or not minimum <= calls.shape[1] <= 6
            or any(x.dtype.kind not in "iu" for x in (chrom, ones, zeros, calls))
            or cm.dtype.kind not in "iuf" or tv.dtype != bool
            or np.any((chrom < 1) | (chrom > 22))
            or np.any(ones < 0) or np.any(zeros < 0) or not np.isin(calls, (0, 1, 2)).all()):
        raise ValueError("Invalid single-allele marker arrays")
    # A map can start below zero. Recombination depends only on within-chromosome distances.
    transitions(chrom, cm)
    if "bp" in data:
        bp = data["bp"]
        if (bp.shape != chrom.shape or bp.dtype.kind not in "iu" or np.any(bp < 1)
                or np.any((chrom[1:] == chrom[:-1]) & (bp[1:] <= bp[:-1]))):
            raise ValueError("Expected unique, ordered base positions per chromosome")


def spaced(chrom, cm, mask):
    """Return indices into the original ordered observations, resetting per chromosome."""
    selected = []
    last = None
    for i in np.flatnonzero(mask):
        if last is None or chrom[i] != chrom[last] or cm[i] - cm[last] >= SPACING_CM:
            selected.append(i)
            last = i
    return np.asarray(selected, dtype=np.intp)


def select(data, *, exclude=()):
    """Choose each map independently from the same unspaced family and references."""
    validate(data)
    chrom, cm = data["chrom"], data["cm"].astype(float, copy=False)
    keep = eligible(data["ones"], data["zeros"], data["calls"])
    exclude = tuple(exclude)
    if exclude:
        if not set(exclude) <= set(range(1, 23)):
            raise ValueError("Expected autosomes numbered 1 through 22")
        keep &= ~np.isin(chrom, exclude)
    if not keep.any():
        raise ValueError("No eligible pedigree observations")
    return {"all": spaced(chrom, cm, keep), "tv": spaced(chrom, cm, keep & data["tv"])}


def audit(data, maps):
    """The input digest and row-index digests identify both maps without exposing calls."""
    original = maps["all"][data["tv"][maps["all"]]]
    shared = len(np.intersect1d(original, maps["tv"], assume_unique=True))
    return dict(selection="transversions_before_spacing", spacing_cm=SPACING_CM,
                all_sites=len(maps["all"]), tv_sites=len(maps["tv"]),
                tv_in_all=len(original), tv_shared=shared,
                **{k+"_indices_sha256": sha256(v.astype("<i8").tobytes()).hexdigest()
                   for k, v in maps.items()})


def trio_scores(fn, data, models):
    """Score direct, disjoint-arm and joint views on each independently spaced map."""
    models = tuple(models)
    if not models or len({m.name for m in models}) != len(models):
        raise ValueError("Supply at least one history with a unique name for each model")
    if data["calls"].ndim != 2 or data["calls"].shape[1] != 3:
        raise ValueError("Expected three columns of calls")
    maps = select(data)
    rows = []
    for mode, idx in maps.items():
        obs = Observations(*(data[k][idx] for k in FIELDS))
        matrix = probabilities(obs.ones, obs.zeros)
        for view, sizes, values in compare(fn, obs, matrix, models):
            top = winners(values)
            for family in models:
                score = values.get(family.name)
                rows.append(dict(markers=mode, view=view, **sizes, model=family.name,
                                 log_ratio=score if score is not None else "NA",
                                 loss=round(max(values.values())-score, 7) if values else "NA",
                                 best=int(family.name in top)))
    return rows, audit(data, maps)
