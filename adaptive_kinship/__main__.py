"""Screen prepared public genotype panels for pairwise autosomal sharing."""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from . import IMPLEMENTATION, __version__
from . import adaptive, background, first_degree_review, gpu, panels, regional, stability


def parser():
    command = argparse.ArgumentParser(prog="adaptive-kinship", description=__doc__)
    command.add_argument("--version", action="version", version=f"adaptive-kinship {__version__}")
    modes = command.add_subparsers(dest="mode", required=True)
    screen = modes.add_parser("screen", help="Fit the genome-wide screen and inspect flagged pairs")
    repeat = modes.add_parser("stability", help="Repeat regional segment checks with two marker selections")
    peers = modes.add_parser("background", help="Compare routed pairs with matched references")
    first = modes.add_parser("first-degree", help="Review named first-degree candidates (experimental)",
                             description="Compare full siblings with parent and child for nominated pairs. "
                             "Review only. Local copy probabilities assume full siblings.")
    first.add_argument("--pair", nargs=2, action="append", required=True, metavar=("A", "B"),
                       help="Two primary genetic IDs with prior first-degree evidence. Repeat for more pairs.")
    first.add_argument("--roh", type=Path, help="External runs of homozygosity TSV for a paired masking check")
    for mode in (screen, repeat, peers, first):
        mode.add_argument("--roster", required=True, type=Path, help="Sample roster TSV")
        mode.add_argument("--archive", required=True, type=Path, help="Packed genotype NPZ")
        mode.add_argument("--snp", required=True, type=Path, help="Ordered GRCh37 marker map")
        mode.add_argument("--out", required=True, type=Path, help="Fresh directory of result tables")
        mode.add_argument("--replay", action="store_true", help="Compare with existing tables in --out")
        mode.add_argument("--fit-cache", type=Path,
                          help="Optional reusable global fit NPZ for unchanged inputs and implementation")
        mode.add_argument("--count-backend", choices=("numpy", "cuda", "rocm"), default="numpy",
                          help="Compute overlaps and diploid mismatches on CPU, NVIDIA or AMD")
        mode.add_argument("--gpu-memory-mib", type=int,
                          help="GPU workspace cap in MiB (default 2048, at most half of free device memory)")
    for mode in (repeat, peers, first):
        mode.add_argument("--pair-batch-size", type=int, default=regional.PAIR_BATCH,
                          help="Recipient pairs per regional correction batch (default %(default)s)")
    for mode in (screen, repeat, first):
        mode.add_argument("--moments", dest="cache", type=Path, help="Optional reusable statistics NPZ")
    for mode in (repeat, peers):
        mode.add_argument("--workers", type=int, choices=range(1, 17), metavar="N", default=1,
                          help="Worker processes from 1 to 16 (default 1)")
    screen.add_argument("--all-pairs", action="store_true", help="Also write all_pairs.tsv")
    peers.add_argument("--cache", required=True, type=Path, help="Separate resumable checkpoint directory")
    peers.add_argument("--exclude", type=Path, help="Reference pair exclusions TSV with id1 and id2")
    peers.add_argument("--counts", type=Path, help="Optional matched allele count NPZ")
    return command


def run(args):
    if args.gpu_memory_mib is not None and (args.gpu_memory_mib < 1 or args.count_backend == "numpy"):
        raise ValueError("--gpu-memory-mib requires a GPU backend and a positive size")
    if not 1 <= getattr(args, "pair_batch_size", 1) < 2**31 // regional.LIMIT:
        raise ValueError("Invalid --pair-batch-size")
    out = args.out.resolve()
    if args.fit_cache:
        fit = args.fit_cache.resolve()
        other = [out, args.cache, args.roster, args.archive, args.snp, getattr(args, "roh", None),
                 getattr(args, "exclude", None), getattr(args, "counts", None)]
        if any(fit.is_relative_to(p.resolve()) or p.resolve().is_relative_to(fit)
               for p in other if p):
            raise ValueError("Use a separate file for --fit-cache")
    if args.cache:
        cache = args.cache.resolve()
        if cache.is_relative_to(out) or out.is_relative_to(cache):
            raise ValueError("Keep the cache and output in separate locations")
        if args.mode == "background" and cache.exists() and not cache.is_dir():
            raise ValueError("Use a directory for --cache")
        inputs = [args.roster, args.archive, args.snp, getattr(args, "roh", None)]
        if args.mode != "background" and cache in [p.resolve() for p in inputs if p]:
            raise ValueError("Use a separate file for --moments")
    manifest = out / "implementation.tsv"
    if args.replay:
        if panels.digest(manifest) != IMPLEMENTATION:
            raise ValueError("Replay requires the original implementation")
    elif out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError("Use a fresh output directory or --replay")

    if args.mode == "screen":
        panel = panels.load_panel(args.roster, args.archive, args.snp)
        with TemporaryDirectory() as tmp:
            dest = Path(tmp) if args.replay else out
            pairs = dest / "all_pairs.tsv" if args.all_pairs else None
            with gpu.counter(args.count_backend, args.gpu_memory_mib) as device:
                adaptive.run(panel, dest, args.cache, pairs, counter=device, fit_cache=args.fit_cache)
            if args.replay:
                if (out / "all_pairs.tsv").exists() != args.all_pairs:
                    raise ValueError("Replay requires the original --all-pairs setting")
                for path in sorted(dest.glob("*.tsv")):
                    if panels.digest(path) != panels.digest(out / path.name):
                        raise ValueError(f"Replay mismatch in {path.name}")
    elif args.mode == "stability":
        stability.run(args)
    elif args.mode == "first-degree":
        first_degree_review.run(args)
    else:
        background.run(args)
    if args.replay:
        print("Replay matched the saved tables.")
    else:
        manifest.write_bytes((panels.ROOT / manifest.name).read_bytes())


def main(argv=None):
    command = parser()
    args = command.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError, KeyError, RuntimeError, subprocess.CalledProcessError) as exc:
        command.error(str(exc))


if __name__ == "__main__":
    main()
