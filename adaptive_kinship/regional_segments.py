"""Direct segment overlap and physical coordinates."""
from collections import defaultdict

import numpy as np

def intersection(a, b):
    """Intersection length of two internally disjoint lists on one chromosome."""
    return sum(max(0, min(y, v)-max(x, u)) for x, y in a for u, v in b)


def overlap(tracts):
    intervals = defaultdict(list)
    for t in tracts:
        intervals[t["chrom"], t["mode"]].append((t["start_cm"], t["end_cm"]))
    return round(sum(intersection(intervals[c, "all"], intervals[c, "tv"]) for c in range(1, 23)), 2)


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
