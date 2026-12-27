"""Batch profile pairs through the existing population and segment checks."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np

from genetic_network.model import require
import prescreen_global as pg
import stage2_validate
from profile_inputs import check_marker_set, fingerprint, read, record, unique_ids, verify


def marker_projection(source, cohort):
    """Match an ordered subset exactly, including allele orientation."""
    def markers(path):
        with path.open(encoding="utf8") as f:
            for line in f:
                if line.strip():
                    name, chrom, _, bp, a, b = line.split()[:6]
                    yield name, int(chrom), int(bp), a, b
    needed = iter(markers(source))
    key = next(needed)
    positions = []
    count = 0
    for count, item in enumerate(markers(cohort), 1):
        if key == item:
            positions.append(count - 1)
            key = next(needed, None)
    require(key is None, "Cohort must contain the same ordered markers and alleles")
    return np.asarray(positions), count


def augment(args, ref, queries, names, folder):
    """Append selected rows once. Outside the aligned set all query calls remain missing."""
    source = args.cohort or args.prepared
    rows = read(source / "panel.tsv", "genetic_id master_id")
    gids = unique_ids(r["genetic_id"] for r in rows)
    require(all((r.get("role") or "PRIMARY") == "PRIMARY" for r in rows), "Use a primary cohort")
    require("profile_query" not in rows[0] and not set(gids).intersection(queries.rows),
            "Cohort overlaps queries or uses reserved profile_query column")
    snp = source / "markers.snp"
    digest = pg.file_sha256(snp)
    m = ref["markers"]
    positions = None
    if digest != ref["files"]["markers.snp"]:
        positions, m = marker_projection(args.prepared / "markers.snp", snp)
    if args.cohort:
        with np.load(source / "panel.npz", allow_pickle=False) as z:
            check_marker_set(z, digest)
            require(z["genetic_id"].tolist() == gids, "Different cohort roster order")
            packed = z["packed_mat"]
    else:
        packed = np.load(source / "packed.npy", mmap_mode="r")
    require(packed.dtype == np.uint8 and packed.shape == (len(gids), (m+3)//4), "Invalid cohort calls")
    for row in rows:
        row["profile_query"] = "0"
    extra = np.full((len(names), 4 * packed.shape[1]), 3, dtype="u1")
    for i, name in enumerate(names):
        extra[i, positions if positions is not None else slice(0, m)] = queries.calls[name]
        row = dict.fromkeys(rows[0], "")
        row.update(genetic_id=name, master_id=name, profile_query="1")
        if "role" in row:
            row["role"] = "PRIMARY"
        rows.append(row)
    added = (extra[:, ::4] << 6) | (extra[:, 1::4] << 4) | (extra[:, 2::4] << 2) | extra[:, 3::4]
    pg.write_tsv(folder / "panel.tsv", rows, list(rows[0]))
    shutil.copyfile(snp, folder / "markers.snp")
    np.savez(folder / "panel.npz", genetic_id=gids + names,
             packed_mat=np.vstack((packed, added)), snp_sha256=digest)
    return set(gids)


def validate(args, ref, queries, entries, out):
    names = unique_ids(args.profile)
    require(set(names) <= queries.rows.keys(), "Unknown validation profile")
    require(args.global_screen or not args.basis_ids, "--basis-ids requires --global-screen")
    require(args.gpu_memory_mib is None or (args.count_backend != "numpy" and args.gpu_memory_mib > 0),
            "Choose a GPU backend and a positive --gpu-memory-mib")
    missing = [name for name in names if not (queries.calls[name] < 3).any()]
    names = [name for name in names if name not in missing]
    require(names or not args.global_screen, "No called profiles for global screening")
    require(args.workers > 0 and (not args.loco or args.with_genetic_kinship),
            "Use positive --workers and supply --with-genetic-kinship for --loco")
    # Both callers use the same loader, including its seed and filters. Keep
    # this cache local to a single immutable augmented bundle.
    loader = lru_cache(maxsize=1)(pg.load_packed_bundle)
    counter = ["--count-backend", args.count_backend]
    if args.gpu_memory_mib is not None:
        counter += ["--gpu-memory-mib", str(args.gpu_memory_mib)]
    with TemporaryDirectory(dir=out) as tmp:
        folder = Path(tmp)
        history = augment(args, ref, queries, names, folder)
        requested = set()
        if args.pairs_tsv:
            for row in read(args.pairs_tsv, "a b"):
                a, b = row["a"], row["b"]
                if a in history:
                    a, b = b, a
                require(a in names and b in history, "Expected a selected profile and a cohort member")
                requested.add((a, b))
            require(requested, "Empty validation pair list")
        kept = [r for r in entries if int(r["kept"]) and r["profile"] in names]
        candidates = {(r["profile"], r["person"]) for r in kept}
        pairs = {(a, b) for a, b in candidates if b in history}
        fit = dict(bundle={k: pg.file_sha256(folder / k) for k in ("panel.tsv", "panel.npz", "markers.snp")},
                   numpy=np.__version__, global_screen=args.global_screen, backend=args.count_backend,
                   basis=pg.file_sha256(args.basis_ids) if args.basis_ids else None,
                   implementation={Path(p).name: pg.file_sha256(Path(p)) for p in
                                   (__file__, pg.__file__, stage2_validate.__file__)})
        fit_file = out / ("global/embedding.npz" if args.global_screen else "embedding.npz")
        if args.reuse:
            inputs = ["global/embedding.npz", "global/prescreen_leads.tsv", "global/identity_audit.tsv",
                      "global/identity_centers.tsv", "global/calibration.tsv",
                      "global/prescreen_manifest.tsv"] if args.global_screen else ["embedding.npz"]
            old = verify(args.reuse, "validation", inputs)
            require(old["fit"] == fit, "Different population fit inputs")
            for k in inputs:
                (out / k).parent.mkdir(exist_ok=True)
                shutil.copyfile(args.reuse / k, out / k)
        if args.global_screen:
            global_dir = out / "global"
            if not args.reuse:
                ids = folder / "queries.txt"
                ids.write_text("".join(x + "\n" for x in names), encoding="utf8")
                options = ["--bundle", str(folder), "--out", str(global_dir), "--query-ids", str(ids),
                           *counter, "--save-ratio-matrix", "--no-uniform-svd"]
                if args.basis_ids:
                    require(set(pg.load_id_file(args.basis_ids)) <= history, "Nonhistorical basis member")
                    options += ["--basis-ids", str(args.basis_ids)]
                pg.main(options, load_bundle=loader)
            for r in read(global_dir / "prescreen_leads.tsv", "a b identity_hold"):
                a, b = (r["a"], r["b"]) if r["a"] in names else (r["b"], r["a"])
                if a in names and b in history and not int(r["identity_hold"]):
                    pairs.add((a, b))
            holds = {frozenset((r["a"], r["b"])) for r in read(global_dir / "identity_audit.tsv", "a b status")
                     if r["status"] in {"hold", "sparse_hold"}}
            pairs = {pair for pair in pairs if frozenset(pair) not in holds}
        if requested:
            pairs = requested
        pg.write_tsv(out / "pairs.tsv", [dict(a=a, b=b) for a, b in sorted(pairs)], ["a", "b"])
        options = ["--bundle", str(folder), "--out", str(out / "stage2"),
                   "--pairs-tsv", str(out / "pairs.tsv"), "--workers", str(args.workers),
                   "--peer-min-snps", str(args.peer_min_snps), "--peer-min-ratio", str(args.peer_min_ratio),
                   "--peer-exclude-col", "profile_query=1"]
        for rule in args.peer_exclude_col:
            options += ["--peer-exclude-col", rule]
        for flag in ("with_pedigree_model", "with_genetic_kinship", "loco"):
            if getattr(args, flag):
                options.append("--" + flag.replace("_", "-"))
        if args.entry_windows:
            windows = sorted({(r["profile"], r["person"], r["chrom"], r["start_cm"], r["end_cm"])
                              for r in kept if (r["profile"], r["person"]) in pairs})
            fields = "a b chrom start_cm end_cm".split()
            pg.write_tsv(out / "windows.tsv", [dict(zip(fields, w)) for w in windows], fields)
            options += ["--pair-windows", str(out / "windows.tsv")]
        if pairs:
            options += (["--embedding", str(fit_file)] if args.global_screen or args.reuse
                        else ["--save-fit", *counter])
            stage2_validate.main(options, load_bundle=loader)
            if not (args.global_screen or args.reuse):
                (out / "stage2/embedding.npz").rename(fit_file)
    record(out, "validation", fit=fit, reference=fingerprint(ref), queries=queries.digests,
           profiles=names, uncalled=missing, pairs=len(pairs),
           missing_from_cohort=sum(b not in history for _, b in candidates),
           entries=pg.file_sha256(args.scan / "entries.tsv"), peer_exclusions=args.peer_exclude_col,
           reused=bool(args.reuse), entry_windows=args.entry_windows, workers=args.workers)
