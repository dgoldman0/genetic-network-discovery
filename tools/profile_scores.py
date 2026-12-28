"""Two-half partner screen, centered historical contrasts and copy-specific checks."""
from __future__ import annotations

from collections import defaultdict
import math

import numpy as np

from genetic_network.model import require
from .profile_inputs import read, unpack, unpack_at


class Grid:
    def __init__(self, folder, key, windows):
        with np.load(folder / (key + ".npz"), allow_pickle=False) as z:
            self.ids, self.views = z["ids"].tolist(), z["views"].tolist()
            self.loc, self.p = z["loc"], z["p"]
        self.index = {x: i for i, x in enumerate(self.ids)}
        self.g = np.load(folder / (key + ".npy"), mmap_mode="r")
        self.bounds = {k: np.searchsorted(self.loc, [int(w[t]) for t in ("left", "mid", "right")])
                       for k, w in windows.items()}

    def unrelated(self, query):
        # Count both heterozygotes and opposite homozygotes at jointly
        # observed sites. Block by rows to avoid a grid-sized temporary.
        keep = []
        for i in range(0, len(self.g), 64):
            ref = self.g[i:i+64]
            het = ((ref == 1) & (query < 3)).sum(1) + ((query == 1) & (ref < 3)).sum(1)
            both = ((ref == 1) & (query == 1)).sum(1)
            opposite = (((ref == 0) & (query == 2)) | ((ref == 2) & (query == 0))).sum(1)
            keep.extend(((both - 2 * opposite) / np.maximum(1, het)).astype("f4") < .0884)
        return np.asarray(keep)

    def nominate(self, calls, windows, tv):
        query = calls[self.loc]
        eligible = self.unrelated(query)
        hits = []
        for key, (lo, mid, hi) in self.bounds.items():
            if min(mid - lo, hi - mid) < 50:
                continue
            x = query[lo:hi]
            other = self.g[:, lo:hi]
            conflicts = ((x == 0) & (other == 2)) | ((x == 2) & (other == 0))
            possible = np.flatnonzero(eligible & (conflicts.sum(1) <= 1))
            for j in possible:
                values = []
                for a, b in ((lo, mid), (mid, hi)):
                    u, v = query[a:b], self.g[j, a:b]
                    ok = (u < 3) & (v < 3)
                    count = int(ok.sum())
                    if (count < 50 or 10 * count < 9 * len(u) or
                            tv[self.loc[a:b][ok]].sum() < 5 or (u[ok] + v[ok] != 2).sum() < 32):
                        break
                    p = self.p[a:b][ok]
                    q = 1 - p
                    odds = np.stack((1/q, .5/q, 0*p, .5/q, .25/(p*q), .5/p, 0*p, .5/p, 1/p), axis=1)
                    score = np.log(.008 + .992 * odds[np.arange(count), 3*u[ok] + v[ok]]).sum()
                    if score < 6:
                        break
                    values.append(round(float(score), 6))
                if len(values) == 2:
                    hits.append((key, self.ids[j], *values))
        used = defaultdict(list)
        for key, who, left, right in sorted(hits, key=lambda r: (-min(r[2:]), r[0], r[1])):
            w = windows[key]
            prev = used[who, w["chrom"]]
            start = float(w["start_cm"])
            if all(abs(start - t) >= 12 for t in prev):
                prev.append(start)
                yield dict(window=key, partner=who, left_lr=left, right_lr=right)


def tract(cm, mismatch, baseline):
    """Likelihood relative to background, followed by marginal sharing probabilities."""
    emission = np.exp(mismatch * math.log(.75) +
                      (1 - mismatch) * np.log((1 - .75 * baseline) / (1 - baseline)))
    gaps = np.diff(cm)
    enter, leave = 1 - np.exp(-.004 * gaps), 1 - np.exp(-.08 * gaps)
    gain, state, prob = 0., .015, []
    for j, lr in enumerate(emission):
        if j:
            state = (1 - state) * enter[j-1] + state * (1 - leave[j-1])
        size = 1 - state + lr * state
        gain += math.log(size)
        state *= lr / size
        prob.append(state)
    beta = 1.
    for j in range(len(prob)-1, -1, -1):
        alpha = prob[j]
        prob[j] = alpha * beta / (1 - alpha + alpha * beta)
        if j:
            x = emission[j] * beta
            beta = (leave[j-1] + (1 - leave[j-1]) * x) / (1 - enter[j-1] + enter[j-1] * x)
    return gain, prob


def detail(raw, allele, p, q, tv, cm, mid, direct=False):
    """Apply both half tests, the two allele contributions and the tract checks."""
    ok = (raw < 3) & (q >= .05) & (q <= .95)
    left = int(ok[:mid].sum())
    x, y, p, q, tv, cm = allele[ok], raw[ok] * .5, p[ok], q[ok], tv[ok], cm[ok]
    delta = x - p
    residual = delta * (y - q)
    variance = delta * delta * q * (1 - q)
    if any(residual[x == a].sum() <= 0 for a in (0, 1)):
        return None
    zs, ztv = [], []
    for sl in (slice(None, left), slice(left, None)):
        if len(x[sl]) < (40 if direct else 25) or tv[sl].sum() < (10 if direct else 5):
            return None
        s, v, t = residual[sl], variance[sl], tv[sl]
        zs.append(s.sum() / math.sqrt(max(1.e-15, v.sum())))
        ztv.append(s[t].sum() / math.sqrt(max(1.e-15, v[t].sum())))
    if min(zs) < 2.5 or min(ztv) <= 1.e-12:
        return None
    mis, e = x + y - 2*x*y, x + q - 2*x*q
    gain, prob = tract(cm, mis, e)
    tv_gain, _ = tract(cm[tv], mis[tv], e[tv])
    peak = min(max(prob[:left]), max(prob[left:]))
    if min(gain, tv_gain) <= 0 or peak < .5:
        return None
    scores = dict(minimum_z=min(zs), minimum_tv_z=min(ztv), gain=gain, tv_gain=tv_gain, peak_min=peak)
    return {k: round(float(v), 8) for k, v in scores.items()}


def half_scores(raw, allele, p, q, tv):
    """First-stage scores before balance, tract and local replication checks."""
    called = raw < 3
    delta = allele - p
    residual = np.where(called, (raw * .5 - q) * delta, 0.)
    variance = called * (delta * delta * q * (1 - q))
    score = residual.sum(1) / np.sqrt(np.maximum(1.e-15, variance.sum(1)))
    tv_score = residual[:, tv].sum(1) / np.sqrt(np.maximum(1.e-15, variance[:, tv].sum(1)))
    valid = (called.sum(1) >= 25) & (called[:, tv].sum(1) >= 5) & (tv_score > 1.e-12)
    return np.where(valid, score, -np.inf)


def shortlist(packed, loc, allele, p, q, tv, mid, direct, *, weak_z=None, save_target=None):
    # The first half must pass independently. Avoid decoding the other
    # half for most rows. Recheck every survivor at full precision.
    if min(mid, len(loc) - mid) < (40 if direct else 25):
        return
    delta = allele[:mid] - p[:mid]
    v = delta * delta * q[:mid] * (1 - q[:mid])
    cutoff = weak_z if save_target else 2.5
    for start in range(0, len(packed), 1024):
        block = packed[start:start+1024]
        raw = unpack(block, loc[:mid])
        ok = raw < 3
        score = np.where(ok, (raw * .5 - q[:mid]) * delta, 0.).sum(axis=1)
        var = (ok * v).sum(axis=1)
        scale = np.sqrt(np.maximum(1.e-15, var))
        candidates = (ok.sum(1) >= (40 if direct else 25)) & (score >= cutoff * scale - 1.e-10)
        good = np.flatnonzero(candidates)
        if not len(good):
            continue
        calls = unpack_at(block, good, loc)
        if save_target:
            # Save both cutoffs independently of the stronger entry filters.
            halves = [half_scores(calls[:, s], allele[s], p[s], q[s], tv[s])
                      for s in (slice(None, mid), slice(mid, None))]
            weakest = np.minimum(*halves)
            for i in np.flatnonzero(weakest >= cutoff):
                save_target(start + int(good[i]), int(weakest[i] >= 2.5))
            # Preserve the exact ordinary shortlist going into detail().
            keep = score[good] >= 2.5 * scale[good] - 1.e-10
            good, calls = good[keep], calls[keep]
        for j, row in zip(good, calls):
            yield start + int(j), row


def contrast(target, opposite, raw, mid):
    """Require lower mismatch to the nominated copy across both halves."""
    def rates(x):
        valid = (raw < 3) & (x < 3)
        if valid.sum() < 250:
            return None
        mismatch = np.abs(raw.astype("i4") - x) * .5
        return [mismatch[s][valid[s]].sum() / max(1, int(valid[s].sum()))
                for s in (slice(None), slice(None, mid), slice(mid, None))]
    a, b = rates(target), rates(opposite)
    if a is None or b is None or not b[0] or a[0]/b[0] > .82 or a[1] >= .92*b[1] or a[2] >= .92*b[2]:
        return None
    return dict(target_mis_rate=round(float(a[0]), 4), opp_parent_mis_rate=round(float(b[0]), 4),
                parent_ratio=round(float(a[0]/b[0]), 4), n_called_win=int(((raw < 3) & (target < 3)).sum()))


def direct_windows(chrom, bp, cm, freq, centromeres):
    """Thin across each chromosome once, then reuse the mask for all copies."""
    for c in np.unique(chrom):
        start, stop = centromeres[int(c)]
        ix = np.flatnonzero(chrom == c)
        grid = cm[ix]
        thin = np.zeros(len(ix), bool)
        last = -1.
        for j in np.flatnonzero((freq[ix] >= .05) & (freq[ix] <= .95)):
            if grid[j] - last >= .005:
                thin[j] = True
                last = grid[j]
        for lo in range(0, int(grid[-1] + .5) - 11, 6):
            l, m, h = np.searchsorted(grid, [lo, lo + 6, lo + 12])
            if h-l < 1800 or min(m-l, h-m) < 600:
                continue
            x, y = int(bp[ix[l]]), int(bp[ix[h-1]])
            if x < stop and y > start:
                continue
            w = dict(window=f"D{c:02d}_{lo:03d}", chrom=int(c), start_bp=x, end_bp=y,
                     start_cm=lo, end_cm=lo + 12)
            yield w, ix[l:h], m-l, ix[l:h][thin[l:h]]


COORDS = "chrom start_bp end_bp start_cm end_cm".split()
SEED = "profile seed window grid partner left_lr right_lr".split()
ENTRY = ("profile subject kind mode views seed window grid partner person".split() + COORDS +
         "kept minimum_z minimum_tv_z gain tv_gain peak_min assignment n_sites_tpl "
         "target_mis_rate opp_parent_mis_rate parent_ratio n_called_win".split())


class Screen:
    def __init__(self, folder, manifest, queries, selected, *, weak_z=None, save_target=None):
        self.queries = queries
        self.weak_z, self.save_target = weak_z, save_target
        self.diploid = queries.diploid.intersection(selected)
        self.ids = [r["genetic_id"] for r in read(folder / "panel.tsv", "genetic_id")]
        require(self.ids and not (set(self.ids) & queries.rows.keys()), "Query and historical IDs collide")
        self.packed = np.load(folder / "packed.npy", mmap_mode="r")
        with np.load(folder / "coordinates.npz") as z:
            self.chrom, self.bp, self.cm = z["chrom"], z["bp"], z["cm"]
        with np.load(folder / "model.npz") as z:
            self.q, self.tv = z["q"], z["tv"]
            if save_target:
                require("array_sites" in z, "Prepare the full pre-filter array_sites union for extension")
                require(self.diploid, "Backward extension requires at least one diploid profile")
        self.windows = {}
        if manifest["grids"]:
            self.windows = {r["window"]: r for r in read(folder / "windows.tsv", "window")}
        self.grids = {tag: Grid(folder, key, self.windows) for tag, key in manifest["grids"].items()}
        self.local = {}
        if "local.npz" in manifest["files"]:
            with np.load(folder / "local.npz") as z:
                self.local = dict(zip(z["indices"], z["families"]))
                self.loci = z["loci"]
            self.local_freq = np.load(folder / "local_freq.npy", mmap_mode="r")
        self.copies = [x for x in selected if x not in self.diploid]
        if self.copies:
            require("centromeres.tsv" in manifest["files"], "Direct scans need a centromere mask")
            self.centromeres = {int(r["chrom"]): (int(r["cent_start"]), int(r["cent_end"]))
                                for r in read(folder / "centromeres.tsv", "chrom cent_start cent_end")}
        self.starts, self.entries, self.assignments = [], [], []

    def starts_for(self, name):
        if name in self.queries.starts:
            return self.queries.starts[name]
        candidates = [dict(grid=tag, profile=name, **hit) for tag, g in self.grids.items()
                      for hit in g.nominate(self.queries.calls[name], self.windows, self.tv)]
        candidates.sort(key=lambda r: (r["window"], r["grid"], r["partner"]))
        for i, row in enumerate(candidates, 1):
            row["seed"] = f"{name}_{i:04d}"
        return candidates

    def hits(self, name, mode, meta, loc, mid, allele, p):
        q, tv, cm = self.q[loc], self.tv[loc], self.cm[loc]
        row = self.queries.rows[name]
        direct = mode == "direct"
        save = None
        if mode == "diploid" and self.save_target:
            def save(j, already):
                self.save_target([name, meta["seed"], self.ids[j], already])
        for j, calls in shortlist(self.packed, loc, allele, p, q, tv, mid, direct,
                                  weak_z=self.weak_z, save_target=save):
            if mode != "diploid" and j in self.local:
                continue
            score = detail(calls, allele, p, q, tv, cm, mid, direct)
            if score:
                yield j, dict(profile=name, subject=row["person"], kind=row["kind"], mode=mode,
                              person=self.ids[j], kept=1, **meta, **score)

    def partner(self, name, row):
        tag, partner, key = row["grid"], row["partner"], row["window"]
        require(tag in self.grids and key in self.windows, "Unknown partner grid or window")
        grid, window = self.grids[tag], self.windows[key]
        require(partner in grid.index, "Unknown partner")
        require(all(k not in row or row[k] == window[k] for k in COORDS), "Changed start coordinates")
        i = grid.index[partner]
        lo, mid, hi = grid.bounds[key]
        sl = slice(lo, hi)
        loc, p, b = grid.loc[sl], grid.p[sl], grid.g[i, sl]
        x = self.queries.calls[name][loc]
        common = (self.q[loc] >= .05) & (self.q[loc] <= .95)
        resolved = (x < 3) & (b < 3) & (x + b != 2)
        meta = dict(seed=row["seed"], window=key, grid=tag, partner=partner, views=grid.views[i],
                    **{k: window[k] for k in COORDS})
        use = common & resolved
        a = (x + b > 2).astype("u1")
        diploid_hits = (self.hits(name, "diploid", meta, loc[use], int(use[:mid-lo].sum()), a[use], p[use])
                        if name in self.diploid else ())
        for j, hit in diploid_hits:
            if j in self.local:
                # Re-resolve on the original grid. Sites excluded by the global
                # frequency cutoff can be informative in the local population.
                pos = loc[resolved]
                f = self.local_freq[self.local[j], np.searchsorted(self.loci, pos)]
                raw = unpack(self.packed[j:j+1], pos)[0]
                second = detail(raw, a[resolved], p[resolved], f, self.tv[pos], self.cm[pos],
                                int(resolved[:mid-lo].sum()))
                hit["kept"] = int(second is not None)
            self.entries.append(hit)

        for first in self.copies:
            profile = self.queries.rows[first]
            other = profile["opposite"]
            if profile.get("template") != name or (other in self.copies and first > other):
                continue
            def conflicts(copy):
                y = self.queries.calls[copy][loc]
                return int(((y < 3) & (b < 3) & (np.abs(y.astype("i4") - b) == 2)).sum())
            u, v = conflicts(first), conflicts(other)
            selected = ([first, other] if max(u, v) <= 1 else
                        [first] if u < v else [other] if v < u else [])
            assignment = "both" if len(selected) == 2 else selected[0] if selected else "ambiguous"
            self.assignments.append(dict(profile=name, seed=row["seed"], first=first, opposite=other,
                                         conflicts_first=u, conflicts_opposite=v, assignment=assignment))
            for copy in selected:
                if copy not in self.copies:
                    continue
                y = self.queries.calls[copy][loc]
                use = common & (y < 3)
                n = int(use.sum())
                if n < 60:
                    continue
                info = dict(meta, assignment=assignment, n_sites_tpl=n)
                for _, hit in self.hits(copy, "template", info, loc[use], int(use[:mid-lo].sum()),
                                        (y[use] == 2).astype("u1"), p[use]):
                    self.entries.append(hit)

    def direct(self):
        hits = []
        for w, whole, split, thin in direct_windows(self.chrom, self.bp, self.cm, self.q, self.centromeres):
            for name in self.copies:
                target = self.queries.calls[name]
                opposite = self.queries.calls[self.queries.rows[name]["opposite"]]
                loc = thin[target[thin] < 3]
                mid = int(np.searchsorted(self.cm[loc], w["start_cm"] + 6))
                if len(loc) < 300 or min(mid, len(loc)-mid) < 100:
                    continue
                meta = dict(w, seed=w["window"], views="direct")
                for j, hit in self.hits(name, "direct", meta, loc, mid, (target[loc] == 2).astype("u1"),
                                        self.q[loc]):
                    if hit["gain"] < 12 or hit["tv_gain"] < 1:
                        continue
                    raw = unpack(self.packed[j:j+1], whole)[0]
                    rates = contrast(target[whole], opposite[whole], raw, split)
                    if rates:
                        for k in ("minimum_z", "minimum_tv_z", "gain", "tv_gain", "peak_min"):
                            hit[k] = round(hit[k], 4 if k == "peak_min" else 3)
                        hits.append(dict(hit, **rates))
        used = defaultdict(list)
        for row in sorted(hits, key=lambda r: (-r["gain"], r["person"], r["chrom"], r["start_cm"])):
            prev = used[row["profile"], row["person"], row["chrom"]]
            if all(abs(row["start_cm"] - t) >= 12 for t in prev):
                prev.append(row["start_cm"])
                self.entries.append(row)

    def run(self):
        sources = {self.queries.rows[x]["template"] for x in self.copies
                   if self.queries.rows[x].get("template")}
        for name in sorted(self.diploid | sources):
            for r in self.starts_for(name):
                self.starts.append({k: r.get(k, "") for k in SEED})
                self.partner(name, r)
        if self.copies:
            self.direct()
