"""Direct segment overlap and physical coordinates."""
from collections import defaultdict
from decimal import Decimal
from math import isfinite
from numbers import Integral, Real

import numpy as np


def intersection(a, b):
    """Intersection length of two internally disjoint lists on one chromosome."""
    return sum(max(0, min(y, v)-max(x, u)) for x, y in a for u, v in b)


def overlap(tracts):
    intervals = defaultdict(list)
    for t in tracts:
        intervals[t["chrom"], t["mode"]].append((t["start_cm"], t["end_cm"]))
    return round(sum(intersection(intervals[c, "all"], intervals[c, "tv"]) for c in range(1, 23)), 2)


def _coordinate(value):
    if isinstance(value, bool) or not isinstance(value, (Real, Decimal)) or not isfinite(value):
        raise ValueError("Expected a finite genetic coordinate")
    # Avoid overflow when subtracting fixed-width integer endpoints.
    return int(value) if isinstance(value, Integral) else value


def _intervals(track):
    for chrom, start, end in track:
        if isinstance(chrom, bool) or not isinstance(chrom, Integral) or chrom < 1:
            raise ValueError("Expected a positive chromosome number")
        start, end = _coordinate(start), _coordinate(end)
        if start >= end:
            raise ValueError("Expected an increasing interval")
        yield int(chrom), start, end


def intersect_tracks(tracks, *, minimum):
    """Return stretches shared by all supplied scans of one pair.

    Supply at least two iterables of (chromosome, start_cm, end_cm) triples
    on the same verified map and genome build. Signed positions are valid.
    Use consistent arithmetic throughout, e.g. floats or Decimal values.

    Return one unrounded triple per combination of intervals on the same
    chromosome whose common length is at least the positive minimum in cM.
    Preserve input order and duplicates. An empty track gives no matches.
    """
    tracks = tuple(tracks)
    minimum = _coordinate(minimum)
    if len(tracks) < 2 or minimum <= 0:
        raise ValueError("Expected at least two tracks and a positive minimum")
    common = list(_intervals(tracks[0]))
    for track in tracks[1:]:
        by_chrom = defaultdict(list)
        for chrom, start, end in _intervals(track):
            by_chrom[chrom].append((start, end))
        matches = []
        for chrom, start, end in common:
            for left, right in by_chrom.get(chrom, ()):
                lo, hi = max(start, left), min(end, right)
                # Intersecting another track can only shorten the common stretch.
                if hi - lo >= minimum:
                    matches.append((chrom, lo, hi))
        common = matches
    return common


def physical(panel, selected, tracts, label):
    """Convert endpoints through the actual retained GRCh37 SNP indices."""
    rows = []
    for t in tracts:
        indices = selected[t["mode"], t["chrom"]]
        pos = []
        for field in ("start_cm", "end_cm"):
            gap = np.abs(panel.cm[indices]-t[field])
            if gap.min() > .005001 or (gap <= .005001).sum() != 1:
                raise ValueError("Ambiguous thinned marker coordinate")
            pos.append(int(panel.bp[indices[gap.argmin()]]))
        if pos[1] < pos[0]:
            raise ValueError("Unordered physical positions")
        rows.append(dict(variant=label, mode=t["mode"], chrom=t["chrom"],
                         start_bp=pos[0], end_bp=pos[1], length_cm=t["len_cm"]))
    return rows
