"""Count reference variation and family coverage in the public Atlas pilot."""
import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from genetic_kinship.reference import reference_counts


# Genetic Pattern Atlas 3ec19a14baeee7f9e6a19f270c3a3574e3b7e329,
# reconstruction/evidence/{binding,archives}.tsv. The pinned reader checks
# the nomination plan, input manifest, roster, genetic map and packed panel.
SOURCES = {
    "panel.py": "202e75641343f30a6a527136b04bfb9d1894e9ad114cb725748791b4c77437c6",
    "records.py": "2ff7ab4431a81859f9985d1aa0f06299a2cefebbab9ac11c38e07648701c2b0c",
}
AVAILABILITY = "7c21a4eae703ded6132adca892c10160b6cb7730a3ff685e9efb6ced1378cf1a"
PARTS = ("left", "center", "right")
BANDS = ("low_count", "common", "one_to_five", "below_one", "uniform")
RULES = {
    "pilot": ("common",),
    "add_one_to_five": ("common", "one_to_five"),
    "add_repeated": ("common", "repeated"),
    "add_all_variable": ("common", "one_to_five", "below_one"),
    "ceiling": ("common", "one_to_five", "below_one", "uniform"),
    "add_in_range": ("common", "in_range"),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load_inputs(args):
    root = args.atlas.resolve() / "reconstruction"
    for name, expected in SOURCES.items():
        require(sha256((root / name).read_bytes()).hexdigest() == expected, name)
    require(sha256(args.availability.read_bytes()).hexdigest() == AVAILABILITY, "Availability digest")
    with gzip.open(args.availability, "rt") as src:
        archive = list(csv.DictReader(src, delimiter="\t"))
    sys.path.insert(0, str(root))
    try:
        import panel
        import records
    finally:
        sys.path.pop(0)
    for module in (panel, records):
        require(Path(module.__file__).resolve() == root / (module.__name__ + ".py"), "Reader path")
    cases, (pools, coords, packed), _ = panel.load(args.plan, args.panel)
    roster = records.rows((args.panel / "panel.tsv").read_bytes())
    require(len(archive) == len(cases) == 83, "Case count")
    tested = {i for case in cases for i in case["order"]}
    require(all(tested.isdisjoint(ref) for ref in pools.values()), "Family in reference")
    return panel, archive, cases, pools, coords, packed, roster


def present(packed, rows, cols):
    """Test both missing bits together, without decoding a family allele."""
    mask = (3 << (6 - 2 * (cols % 4))).astype(np.uint8)
    return (packed[np.ix_(rows, cols // 4)] & mask) != mask


def classify(counts):
    """Split only the pilot's exclusions by unsmoothed minor fraction."""
    n, k, f = counts.observed, counts.minor, counts.smoothed
    common = (n >= 10) & (f >= .05) & (f <= .95)
    excluded = (n >= 10) & ~common
    # Supplemental check. The pilot's (f - .02)/.96 is a probability
    # only when the smoothed minor fraction is at least 1/50.
    return dict(low_count=n < 10, common=common,
                one_to_five=excluded & (100 * k >= n),
                below_one=excluded & (k > 0) & (100 * k < n),
                uniform=excluded & (k == 0),
                repeated=excluded & (counts.minor_profiles >= 2),
                in_range=excluded & (k > 0) & (50 * (k + .5) >= n + 1))


def windows(case, coords, packed):
    cm, index = coords[case["chrom"]]
    edges = float(case["midpoint"]) + np.array([-12, -4, 4, 12])
    part = np.searchsorted(edges, cm, side="right") - 1
    keep = (part >= 0) & (part < 3)
    cols = index[keep].astype(int)
    child, parent, a, b = present(packed, case["order"], cols)
    gap = (part[keep] == 1) & ~parent
    flank = child & (parent | a | b)
    targets = (flank & (part[keep] == 0), gap & child & (a | b), flank & (part[keep] == 2))
    return cols, targets, gap, child, a, b


def count_case(case, coords, packed, ref, unpack, archived):
    cols, targets, gap, child, a, b = windows(case, coords, packed)
    bands = classify(reference_counts(unpack(packed, ref, cols)))
    common = bands["common"]
    center = targets[1]
    nleft, n, nright = [int((part & common).sum()) for part in targets]
    best = b if (gap & b & common).sum() > (gap & a & common).sum() else a
    check = dict(cohort=case["cohort"], family=case["family"], group=case["group"],
                 reference=len(ref), gaps=(gap & child).sum(),
                 uncovered=(gap & child & ~a & ~b).sum(), covered=center.sum(),
                 low_count=(center & bands["low_count"]).sum(),
                 rare=(center & ~common & ~bands["low_count"]).sum(),
                 unique_a=(center & a & ~b).sum(), unique_b=(center & b & ~a).sum(),
                 left=nleft, right=nright, n=n, both=(center & common & a & b).sum(),
                 extra=(center & common & ~best).sum(), supported=int(min(nleft, n, nright) >= 20))
    require({k: str(v) for k, v in check.items()} == archived, "Pilot coverage mismatch")
    rows = []
    for name, target in zip(PARTS, targets, strict=True):
        counts = {key: int((target & mask).sum()) for key, mask in bands.items()}
        require(sum(counts[k] for k in BANDS) == target.sum(), "Unclassified marker")
        rows.append(dict(part=name, **counts))
    return rows, cols[center]


def site_pairs(dosages, sites):
    """Pool distinct within-site pairs at each marker, with the rest counted between sites."""
    total, discord = reference_counts(dosages).pair_counts()
    within, errors = np.zeros_like(total), np.zeros_like(discord)
    for rows in sites:
        if len(rows) > 1:
            n, d = reference_counts(dosages[rows]).pair_counts()
            within += n
            errors += d
    between = total - within
    ok = (within > 0) & (between > 0)
    return errors[ok] / within[ok], (discord[ok] - errors[ok]) / between[ok]


def diagnostics(cohort, columns, roster, ref, packed, unpack, batch):
    sites = defaultdict(list)
    for i, j in enumerate(ref):
        row = roster[j]
        require(row["site"] and row["country"], "Missing site label")
        sites[row["country"], row["site"]].append(i)
    cols = np.unique(np.concatenate(columns))
    holdouts = disagreements = 0
    within, between = [], []
    totals = dict.fromkeys(BANDS, 0)
    for start in range(0, len(cols), batch):
        data = unpack(packed, ref, cols[start:start+batch])
        counts = reference_counts(data)
        for key, mask in classify(counts).items():
            if key in totals:
                totals[key] += int(mask.sum())
        n, d = counts.uniform_holdouts(10)
        holdouts += int(n.sum())
        disagreements += float(d.sum())
        w, b = site_pairs(data[:, counts.observed >= 10], sites.values())
        within.extend(w)
        between.extend(b)
    require(sum(totals.values()) == len(cols), "Marker census")
    require(within and sum(between) > 0, "Insufficient reference pairs")
    w, b = np.mean(within), np.mean(between)
    return dict(cohort=cohort, profiles=len(ref), sites=len(sites), markers=len(cols),
                **totals, holdouts=holdouts, disagreements=disagreements,
                site_markers=len(within), within=f"{w:.9f}", between=f"{b:.9f}",
                contrast=f"{1-w/b:.9f}")


def summarize(rows):
    """Tabulate the coverage rules and partition the central observations by pilot status."""
    by_case = defaultdict(list)
    for row in rows:
        by_case[row["case"]].append(row)
    for parts in by_case.values():
        require(tuple(r["part"] for r in parts) == PARTS, "Missing or unordered case parts")
    pilot = {i for i, parts in by_case.items() if parts[0]["pilot"]}
    old_groups = {by_case[i][0]["group"] for i in pilot}
    coverage, supported = [], {}
    for name, keys in RULES.items():
        eligible = set()
        total = usable = 0
        for i, parts in by_case.items():
            sizes = [sum(r[k] for k in keys) for r in parts]
            total += sizes[1]
            if min(sizes) >= 20:
                eligible.add(i)
                usable += sizes[1]
        require(pilot <= eligible and (name != "pilot" or eligible == pilot), "Lost pilot case")
        supported[name] = eligible
        new = eligible - pilot
        groups = {by_case[i][0]["group"] for i in eligible}
        outside = sum(by_case[i][0]["cohort"] != "carpathian_migration" for i in eligible)
        overlap = sum(by_case[i][0]["group"] in old_groups for i in new)
        coverage.append(dict(rule=name, central=total, eligible_central=usable, children=len(eligible),
                             additional=len(new), outside=outside, groups=len(groups),
                             new_groups=len(groups - old_groups), additional_in_old_groups=overlap))

    variable = supported["add_all_variable"]
    bands = []
    for scope, ids in (("all", set(by_case)), ("pilot", pilot), ("additional", variable - pilot),
                       ("remaining", set(by_case) - variable)):
        counts = {k: sum(by_case[i][1][k] for i in ids) for k in (*BANDS, "repeated", "in_range")}
        bands.append(dict(scope=scope, children=len(ids), **counts))
    return coverage, bands


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("atlas", "plan", "availability", "panel", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--batch", type=int, default=1024, help="Markers per reference diagnostic batch")
    args = parser.parse_args()
    require(args.batch > 0 and not args.out.exists(), "Positive batch and fresh output required")
    panel, archive, cases, pools, coords, packed, roster = load_inputs(args)
    rows, columns = [], defaultdict(list)
    for i, (case, archived) in enumerate(zip(cases, archive, strict=True)):
        cohort = case["cohort"]
        require(archived.pop("case") == str(i), "Archive order")
        parts, cols = count_case(case, coords, packed, pools[cohort], panel.unpack, archived)
        columns[cohort].append(cols)
        rows.extend(dict(case=i, cohort=cohort, group=case["group"],
                         pilot=int(archived["supported"]), **part) for part in parts)
    reference = [diagnostics(c, columns[c], roster, pools[c], packed, panel.unpack, args.batch)
                 for c in sorted(columns)]
    coverage, bands = summarize(rows)
    args.out.mkdir(parents=True)
    for name, table in (("cases", rows), ("coverage", coverage), ("reference", reference),
                        ("bands", bands)):
        with (args.out / (name + ".tsv")).open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)


if __name__ == "__main__":
    main()
