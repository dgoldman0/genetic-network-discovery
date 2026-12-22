"""Check whether both marker sets support the same genomic interval."""
from collections import defaultdict

from .adaptive import segment_support

MINIMUM = 1200  # hundredths of a centimorgan
FIELDS = ("llr_all", "llr_tv", "tract_k1_alt_all", "tract_k1_ref_all")


def coincident(tracts):
    """Return the union of intersections in integer hundredths of a centimorgan."""
    grouped = defaultdict(list)
    for r in tracts:
        a, b = (round(float(r[f+"_cm"])*100) for f in ("start", "end"))
        if b < a or r["mode"] not in ("all", "tv"):
            raise ValueError("Invalid tract")
        grouped[int(r["chrom"]), r["mode"]].append((a, b))
    intervals = sorted((c, max(x, u), min(y, v)) for (c, mode), track in grouped.items()
                       if mode == "all" for x, y in track for u, v in grouped.get((c, "tv"), ())
                       if max(x, u) < min(y, v))
    parts = []
    for c, a, b in intervals:
        if parts and parts[-1][0] == c and parts[-1][2] >= a:
            _, lo, hi = parts.pop()
            a, b = lo, max(b, hi)
        parts.append((c, a, b))
    return parts


def audit(h, tracts, disposition):
    """The original disposition includes the identity and allele checks."""
    if disposition != "segment":
        return None
    parts = coincident(tracts)
    lengths = [b-a for _, a, b in parts if b-a >= MINIMUM]
    total = sum(lengths)/100
    longest = max(lengths, default=0)/100
    revised = dict(h, ibd_cm_all=total, ibd_cm_tv=total,
                   max_tract_all=longest, max_tract_tv=longest)
    return dict(overlaps=",".join(f"{c}:{a/100:.2f}-{b/100:.2f}" for c, a, b in parts) or "none",
                total_cm=total, longest_cm=longest, **{k: h[k] for k in FIELDS},
                any_12=int(bool(lengths)), joint=int(segment_support(revised)))


def location_disposition(h, tracts, disposition):
    """Opt in to the joint-length requirement after the usual segment checks."""
    measurements = audit(h, tracts, disposition)
    return "genome" if measurements and not measurements["joint"] else disposition
