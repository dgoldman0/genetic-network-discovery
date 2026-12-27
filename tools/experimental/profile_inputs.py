"""Validated, versioned inputs for the experimental modern profile screen."""
from __future__ import annotations

from collections import defaultdict
from contextlib import contextmanager
import csv
from hashlib import sha256
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np

from genetic_network.model import Span, decode, encode, label, require
from prescreen_global import file_sha256, load_autosomal_map


def read(path, fields):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        names = reader.fieldnames or []
        require(len(set(names)) == len(names) and set(fields.split()) <= set(names),
                f"Expected distinct columns including {fields} in {path.name}")
        rows = list(reader)
        require(all(None not in r and None not in r.values() for r in rows),
                f"Ragged record in {path.name}")
        return rows


def unique_ids(values):
    names = [label(x) for x in values]
    require(names and len(set(names)) == len(names), "Empty or repeated IDs")
    return names


def span(row):
    return Span.parse([int(row[k]) for k in ("chrom", "start_bp", "end_bp")] +
                      [row["start_cm"], row["end_cm"]])


@contextmanager
def fresh(out):
    """Keep incomplete output private and leave existing results untouched."""
    if out.exists() or out.is_symlink():
        raise ValueError(f"Choose a fresh destination: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent, prefix=".profiles-") as temp:
        work = Path(temp) / "run"
        work.mkdir(mode=0o700)
        yield work
        if out.exists() or out.is_symlink():
            raise ValueError(f"Output appeared during the run: {out}")
        work.rename(out)


def fingerprint(obj):
    return sha256(encode(obj).encode()).hexdigest()


def record(out, kind, **info):
    files = {str(p.relative_to(out)): file_sha256(p) for p in sorted(out.rglob("*")) if p.is_file()}
    manifest = dict(schema=1, kind=kind, files=files, **info)
    (out / "manifest.json").write_text(encode(manifest) + "\n", encoding="utf-8")
    return manifest


def verify(folder, kind, only=None):
    manifest = decode((folder / "manifest.json").read_text(encoding="utf-8"))
    require(manifest["schema"] == 1 and manifest["kind"] == kind, f"Expected a {kind} directory")
    files = manifest["files"]
    for name in files if only is None else only:
        require(name in files and file_sha256(folder / name) == files[name],
                f"Changed {kind} input: {name}")
    return manifest


def unpack(packed, loc):
    return (packed[:, loc >> 2] >> (6 - 2 * (loc & 3)).astype("u1")) & 3


def check_marker_set(z, digest):
    require("snp_sha256" in z and str(z["snp_sha256"]) == digest, "Different marker order or alleles")


def calls_of(z, name, shape, high=3):
    a = z[name]
    require(a.dtype == np.uint8 and a.shape == shape and a.max(initial=0) <= high,
            f"Invalid {name} matrix, expected uint8 {shape}")
    return a


def local_reference(rows, packed, loci, out):
    # A leave-one-family-out repeat on the modern marker union. Use only
    # explicit representatives, never a second copy of a related person.
    local = [i for i, r in enumerate(rows) if r.get("local_family")]
    if not local:
        return
    reps = [i for i in local if rows[i]["local_representative"] == "1"]
    names = unique_ids(rows[i]["local_family"] for i in reps)
    require(set(names) == {rows[i]["local_family"] for i in local},
            "Require one representative per local family")
    fam = [names.index(rows[i]["local_family"]) for i in local]
    np.savez(out / "local.npz", indices=local, families=fam, loci=loci)
    freq = np.lib.format.open_memmap(out / "local_freq.npy", mode="w+", dtype="f8",
                                     shape=(len(reps), len(loci)))
    for lo in range(0, len(loci), 4096):
        sel = slice(lo, lo + 4096)
        pos = loci[sel]
        raw = unpack_at(packed, reps, pos)
        valid = raw < 3
        count = valid.sum(0) - valid
        raw[~valid] = 0
        values = (raw.sum(0) - raw) / np.maximum(1, 2 * count)
        values[count < 10] = -1
        freq[:, sel] = values
    freq.flush()


def unpack_at(packed, rows, loc):
    raw = packed[np.asarray(rows)[:, None], loc >> 2]
    return (raw >> (6 - 2 * (loc & 3)).astype("u1")) & 3


def prepare(args, out):
    bundle, ref = args.bundle, args.reference
    marker_file = bundle / "markers.snp"
    smap = load_autosomal_map(marker_file, exclude_regions=False)
    digest = file_sha256(marker_file)
    m = smap.total_markers
    require(m == len(smap.idx) and np.all(np.diff(smap.bp)[np.diff(smap.chrom) == 0] > 0),
            "Use a strictly ordered, autosomal biallelic marker set")
    rows = read(bundle / "panel.tsv", "genetic_id master_id")
    ids = unique_ids(r["genetic_id"] for r in rows)
    require(all((r.get("role") or "PRIMARY") == "PRIMARY" for r in rows),
            "Select one primary assay per historical person")
    unique_ids(r["master_id"] for r in rows)
    with np.load(bundle / "panel.npz", allow_pickle=False) as z:
        check_marker_set(z, digest)
        require(z["genetic_id"].tolist() == ids, "Different historical roster order")
        packed = calls_of(z, "packed_mat", (len(ids), (m + 3) // 4), 255)
    with np.load(ref / "map.npz", allow_pickle=False) as z:
        check_marker_set(z, digest)
        freq = z["q"].astype("f8")
        cm = z["cm"].astype("f8") if "cm" in z else smap.cm
        # The filtered partner grids cannot reconstruct the original array union.
        extra = {}
        if "array_sites" in z:
            sites = z["array_sites"]
            require(sites.ndim == 1 and sites.dtype.kind in "iu" and len(sites)
                    and 0 <= sites[0] and sites[-1] < m and (sites[1:] > sites[:-1]).all(),
                    "Expected increasing marker indexes in array_sites")
            extra["array_sites"] = sites.astype("i8")
        if "tv" in z:
            require(np.array_equal(z["tv"], smap.tv), "Different transversion mask")
    require(freq.shape == (m,) and ((freq >= 0) & (freq <= 1)).all(), "Invalid reference frequencies")
    require(cm.shape == (m,) and (cm >= 0).all() and
            np.allclose(cm, smap.cm, rtol=0, atol=0.0001) and
            np.all(np.diff(cm)[np.diff(smap.chrom) == 0] >= 0), "Different or unsorted genetic map")
    np.save(out / "packed.npy", packed)
    np.savez(out / "coordinates.npz", chrom=smap.chrom, bp=smap.bp, cm=cm)
    np.savez(out / "model.npz", q=freq, tv=smap.tv, **extra)
    for name in ("markers.snp", "panel.tsv"):
        shutil.copyfile(bundle / name, out / name)

    grids = {}
    loci = []
    for path in sorted(ref.glob("*.npz")):
        if path.name == "map.npz":
            continue
        tag = label(path.stem)
        with np.load(path, allow_pickle=False) as z:
            check_marker_set(z, digest)
            partners = unique_ids(z["ids"].tolist())
            loc, p = z["loc"], z["p"].astype("f8")
            require(loc.dtype.kind in "iu" and loc.ndim == 1 and len(loc) and
                    0 <= loc[0] and loc[-1] < m and (loc[1:] > loc[:-1]).all(),
                    f"Invalid marker indexes for {tag}")
            if extra:
                require(np.isin(loc, extra["array_sites"]).all(), f"array_sites omits markers from {tag}")
            require(p.shape == loc.shape and ((p > 0) & (p < 1)).all(), "Invalid partner frequencies")
            g = calls_of(z, "g", (len(partners), len(loc)))
            views = z["views"].tolist() if "views" in z else ["default"] * len(partners)
            require(len(views) == len(partners) and
                    all(label(v) and all(v.split(",")) for v in views), "Invalid grid views")
        key = f"grid{len(grids)}"
        grids[tag] = key
        np.save(out / (key + ".npy"), g)
        np.savez(out / (key + ".npz"), loc=loc.astype("i8"), p=p, ids=partners, views=views)
        loci.append(loc)
    if grids:
        windows = read(ref / "windows.tsv", "window chrom start_bp end_bp start_cm end_cm left mid right")
        unique_ids(r["window"] for r in windows)
        for row in windows:
            s = span(row)
            l, mid, h = (int(row[k]) for k in ("left", "mid", "right"))
            require(0 <= l <= mid <= h <= m and l < h and smap.chrom[l] == smap.chrom[h-1] == s.chrom and
                    s.start_bp <= smap.bp[l] <= smap.bp[h-1] <= s.end_bp,
                    f"Invalid window {row['window']}")
        shutil.copyfile(ref / "windows.tsv", out / "windows.tsv")
    if (ref / "centromeres.tsv").exists():
        cent = read(ref / "centromeres.tsv", "chrom cent_start cent_end")
        require(len(cent) == len({int(r["chrom"]) for r in cent}) and
                all(0 <= int(r["cent_start"]) <= int(r["cent_end"]) for r in cent) and
                set(smap.chrom) <= {int(r["chrom"]) for r in cent}, "Invalid centromere mask")
        shutil.copyfile(ref / "centromeres.tsv", out / "centromeres.tsv")
    if loci:
        local_reference(rows, packed, np.unique(np.concatenate(loci)), out)
    record(out, "reference", build=label(args.build), grids=grids, markers=m, profiles=len(ids),
           source_panel=file_sha256(bundle / "panel.npz"), source_map=file_sha256(ref / "map.npz"))


class Queries:
    def __init__(self, path, manifest):
        rows = read(path / "profiles.tsv", "profile person kind")
        names = unique_ids(r["profile"] for r in rows)
        self.rows = dict(zip(names, rows))
        with np.load(path / "calls.npz", allow_pickle=False) as z:
            check_marker_set(z, manifest["files"]["markers.snp"])
            require(z["profile"].tolist() == names, "Different profile order")
            data = calls_of(z, "calls", (len(rows), manifest["markers"]))
        self.calls = dict(zip(names, data))
        self.diploid = {x for x, r in self.rows.items() if r["kind"] in {"observed", "imputed"}}
        for name, row in self.rows.items():
            label(row["person"])
            opposite, source = row.get("opposite"), row.get("template")
            if name in self.diploid:
                require(not opposite and not source and manifest["grids"],
                        "Diploid profiles require a modern reference grid")
                continue
            require(row["kind"] in {"phased", "inferred"} and not (self.calls[name] == 1).any(),
                    "Expected a single phased or inferred copy encoded as 0/2/3")
            require(opposite in self.rows and opposite != name and opposite not in self.diploid,
                    "Direct copy screening requires a different comparison copy")
            if source:
                pair = self.rows[opposite]
                require(source in self.diploid and pair.get("opposite") == name and
                        pair.get("template") == source, "Template copies must be a reciprocal pair")
        self.starts = defaultdict(list)
        paths = ["profiles.tsv", "calls.npz"]
        if (path / "starts.tsv").exists():
            paths.append("starts.tsv")
            for r in read(path / "starts.tsv", "profile seed grid partner window"):
                require(r["profile"] in self.diploid, "Unknown diploid start profile")
                self.starts[r["profile"]].append(r)
            for seeds in self.starts.values():
                unique_ids(s["seed"] for s in seeds)
                require(len({(s["grid"], s["partner"], s["window"]) for s in seeds}) == len(seeds),
                        "Duplicate partner window")
        self.digests = {k: file_sha256(path / k) for k in paths}
