"""Optional matched-position read statistics, independent of segment ranking."""
from types import SimpleNamespace

import numpy as np

from .read_stats import components, genotype
from .panels import digest


FIELDS = ("study id1 id2 region markers sites between within_left within_right residual").split()


def load_counts(path, snp):
    with np.load(path, allow_pickle=False) as f:
        if str(f["snp_sha256"]) != digest(snp):
            raise ValueError("Counts and panel use different marker maps")
        p = SimpleNamespace(**{k: f[k] for k in ("genetic_id", "chrom", "bp", "cm", "tv", "a", "b")})
    ids = p.genetic_id.tolist()
    if (p.genetic_id.ndim != 1 or p.genetic_id.dtype.kind != "U" or len(ids) != len(set(ids))
            or any(not s.strip() for s in ids)):
        raise ValueError("Expected unique genetic IDs in the read archive")
    if (p.bp.dtype.kind not in "iu" or p.chrom.dtype.kind not in "iu" or p.tv.dtype != bool
            or any(x.shape != (len(p.bp),) for x in (p.chrom, p.bp, p.cm, p.tv))
            or not np.isfinite(p.cm).all() or np.any((p.chrom < 1) | (p.chrom > 22) | (p.bp < 1))
            or np.any((p.chrom[1:] < p.chrom[:-1]) | ((p.chrom[1:] == p.chrom[:-1]) &
                                                     (p.bp[1:] <= p.bp[:-1])))):
        raise ValueError("Expected unique, ordered autosomal positions")
    if any(x.shape != (len(ids), len(p.bp)) or x.dtype.kind not in "iu" or
           np.any((x < 0) | (x > 10**8)) for x in (p.a, p.b)):
        raise ValueError("Expected two aligned nonnegative integer allele count matrices")
    p.ticks = np.rint(p.cm*100).astype(int)
    p.lookup = {s: i for i, s in enumerate(ids)}
    p.calls = {}
    return p


def sample(p, person):
    if person not in p.calls:
        i = p.lookup[person]
        a, b = (x[i].astype(np.int32) for x in (p.a, p.b))
        p.calls[person] = SimpleNamespace(a=a, b=b, depth=a+b, g=genotype(a, b),
                                          fraction=a/np.maximum(1, a+b))
    return p.calls[person]


def describe(p, ids, intervals):
    if p is None or not {ids["id1"], ids["id2"]}.issubset(p.lookup):
        return []
    a, b = (sample(p, ids[k]) for k in ("id1", "id2"))
    called = (a.g >= 0) & (b.g >= 0)
    x, y = a.fraction, b.fraction
    rates = components(a, b, x*(1-y)+y*(1-x))
    regions = dict(genome=called)
    if intervals != "none":
        inside = np.zeros(len(called), bool)
        for item in intervals.split(","):
            c, lo, hi = item.split(":")
            inside |= ((p.chrom == int(c)) & (p.ticks >= round(100*float(lo))) &
                       (p.ticks <= round(100*float(hi))))
        regions.update(segments=called & inside, remainder=called & ~inside)
    rows = []
    for region, use in regions.items():
        for mode, mask in (("all", use), ("tv", use & p.tv)):
            n = int(mask.sum())
            rows.append(dict(**ids, region=region, markers=mode, sites=n, **{
                k: round(float(rates[k][mask].mean()), 9) if n else "NA" for k in FIELDS[6:]}))
    return rows
