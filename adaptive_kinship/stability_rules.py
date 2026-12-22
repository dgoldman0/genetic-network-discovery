"""Marker stability decisions on a 0.01 cM grid, independent of genotype files."""
from collections import defaultdict

DRAWS = 20
MAJORITY = 11
LEVELS = (5, MAJORITY, 15, DRAWS)
ARMS = ("priority", "density")
WIDTH = 1200


def encode(parts):
    return ",".join(f"{c}:{x/100:.2f}:{y/100:.2f}" for c, x, y in parts) or "none"


def profile(intervals):
    """Sweep half-open intervals. Each draw supplies a disjoint union."""
    changes = defaultdict(int)
    for c, start, end in intervals:
        if start >= end:
            raise ValueError("Empty interval")
        changes[c, start] += 1
        changes[c, end] -= 1
    active = 0
    prev = None
    for (c, pos), change in sorted(changes.items()):
        if change == 0:
            continue
        if active:
            if c != prev[0]:
                raise ValueError("Vote carried across chromosomes")
            yield c, prev[1], pos, active
        active += change
        prev = (c, pos)


def frequencies(anchor, draws):
    """Map pointwise votes and find the most frequently covered full 12 cM window."""
    if len(draws) != DRAWS:
        raise ValueError("Incomplete set of marker selections")
    by_chr = defaultdict(list)
    for c, x, y in anchor:
        by_chr[c].append((x, y))
    intervals = []
    starts = []
    for draw in draws:
        prev = (0, 0)
        for c, x, y in draw:
            if (c, x) < prev or y-x < WIDTH or not 1 <= c <= 22:
                raise ValueError("Expected sorted disjoint qualifying intervals")
            prev = c, y
            intervals.append((c, x, y))
            for a, b in by_chr[c]:
                lo, hi = max(a, x), min(b, y)
                if hi-lo >= WIDTH:
                    # A span of exactly 12 cM admits one start, including its left endpoint.
                    starts.append((c, lo, hi-WIDTH+1))
    best, locus = 0, "none"
    for c, lo, _, count in profile(starts):
        if count > best:
            best, locus = count, encode([(c, lo, lo+WIDTH)])
    tracks = defaultdict(list)
    for c, a, b, count in profile(intervals):
        tracks[c].append(f"{a/100:.2f}:{b/100:.2f}:{count}")
    return dict(passes=sum(bool(d) for d in draws), votes=best, window=locus), [
        dict(chrom=c, intervals=",".join(parts)) for c, parts in tracks.items()]


def outcomes(rows, prefix=""):
    """Count pairs with sufficient votes anywhere and at the same location."""
    out = {}
    for arm in ARMS:
        for value in ("passes", "votes"):
            for k in LEVELS:
                field = f"{arm}_{value}"
                out[f"{prefix}{field}_{k}"] = sum(int(r[field]) >= k for r in rows)
    return out
