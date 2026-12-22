"""Read-only search for changes of partner on one source map."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations

from .model import encode, require


FIELDS = ("junction basis source chrom focal left right geometry gap_cm first_bp last_bp "
          "left_start_bp left_end_bp left_start_cm left_end_cm left_ref "
          "right_start_bp right_end_bp right_start_cm right_end_cm right_ref "
          "families sites gap_years").split()
REPEATS = ("basis source chrom left right focal_a focal_b family_a family_b "
           "first_bp last_bp start_cm end_cm junction_a junction_b").split()


def junction_id(panel, basis, source, people, left, right):
    """Bind the orientation and both complete witnesses to the release."""
    arms = [[span.values(), ref] for span, ref in (left, right)]
    return sha256(encode([panel.digest, basis, source, people, arms]).encode()).hexdigest()


def geometry(left, right):
    """Require an exclusive flank at each end in both coordinate systems."""
    if not (left.chrom == right.chrom and left.start_bp < right.start_bp
            and left.end_bp < right.end_bp and left.start_cm < right.start_cm
            and left.end_cm < right.end_cm):
        return None
    gap = right.start_cm - left.end_cm
    # Equal map positions can be physically separated on a flat stretch.
    if ((gap < 0 and right.start_bp >= left.end_bp) or
            (gap > 0 and right.start_bp <= left.end_bp)):
        return None
    return gap


def _allowed(layer, people, families, independent):
    return ((not independent or len({families[p] for p in people}) == len(people))
            and all(not layer.held(pair) and pair not in layer.hidden
                    for pair in combinations(sorted(people), 2)))


def _arm(name, span, ref):
    fields = ("start_bp", "end_bp", "start_cm", "end_cm", "ref")
    return {name + "_" + k: v for k, v in zip(fields, [*span.values()[1:], ref], strict=True)}


def report(layer, intervals, families, times, independent, region, maximum):
    """Compare staggered arms even when a requested region lies between them."""
    require(maximum >= 0, "Expected a nonnegative gap in cM")
    panel = layer.panel
    index = defaultdict(list)
    for basis, source, a, b, span, ref in intervals:
        if span.length < panel.minimum or (region and region[0] != span.chrom):
            continue
        for focal, partner in ((a, b), (b, a)):
            index[basis, source, span.chrom, focal].append((span, partner, ref))

    rows, repeats = [], []
    shared = defaultdict(list)
    for (basis, source, chrom, focal), arms in index.items():
        active = []
        for right, b, rb in sorted(arms, key=lambda item: (item[0].start_cm, item)):
            active = [item for item in active if right.start_cm - item[0].end_cm <= maximum]
            for left, a, ra in active:
                gap = geometry(left, right)
                people = (focal, a, b)
                if a == b or gap is None or not _allowed(layer, people, families, independent):
                    continue
                first, last = sorted((left.end_bp, right.start_bp))
                if region and (region[2] < first or last < region[1]):
                    continue
                key = junction_id(panel, basis, source, people, (left, ra), (right, rb))
                known = [times[x] for x in people]
                years = ("NA" if None in known else
                         max(0, max(t.first for t in known) - min(t.last for t in known)))
                rows.append(dict(junction=key, basis=basis, source=source, chrom=chrom,
                                 focal=focal, left=a, right=b, gap_cm=str(gap),
                                 geometry="gap" if gap > 0 else "overlap" if gap < 0 else "touch",
                                 first_bp=first, last_bp=last, gap_years=years,
                                 families=encode([families[x] for x in people]),
                                 sites=encode([panel.people[x].get("site") for x in people]),
                                 **_arm("left", left, ra), **_arm("right", right, rb)))
                lo, hi = sorted((left.end_cm, right.start_cm))
                shared[basis, source, chrom, a, b].append((first, last, lo, hi, focal, key))
            active.append((right, b, rb))

    # Report actual intersections. A chain of touching bands need not share one position.
    for (basis, source, chrom, a, b), bands in shared.items():
        active = []
        for first, last, lo, hi, focal, key in sorted(bands):
            active = [x for x in active if x[0] >= first]
            for end, low, high, other, ref in active:
                if (other == focal or high < lo or hi < low or
                        not _allowed(layer, (other, focal, a, b), families, independent)):
                    continue
                repeats.append(dict(basis=basis, source=source, chrom=chrom, left=a, right=b,
                                    focal_a=other, focal_b=focal, family_a=families[other],
                                    family_b=families[focal], first_bp=first, last_bp=min(end, last),
                                    start_cm=str(max(lo, low)), end_cm=str(min(hi, high)),
                                    junction_a=ref, junction_b=key))
            active.append((last, lo, hi, focal, key))

    rows.sort(key=lambda r: (r["chrom"], r["first_bp"], r["last_bp"], r["junction"]))
    repeats.sort(key=lambda r: (r["chrom"], r["first_bp"], r["junction_a"], r["junction_b"]))
    return {"junctions": (rows, FIELDS), "recurrences": (repeats, REPEATS)}
