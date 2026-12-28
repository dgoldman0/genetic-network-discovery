"""Build the three distributions and verify installations from a committed source tree."""
import argparse
from email.parser import BytesParser
import gzip
from hashlib import sha256
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
import time
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from install_checks import check_installs

ROOT = Path(__file__).resolve().parents[1]
PROJECTS = {"genetic-network-discovery": ".", "genetic-kinship": "genetic_kinship",
            "adaptive-kinship": "adaptive_kinship"}


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def normalized_sdist(path, epoch):
    """Keep the backend's file bytes and remove machine-specific owner and clock fields."""
    result = io.BytesIO()
    with tarfile.open(path) as src, tarfile.open(fileobj=result, mode="w") as dest:
        for member in sorted(src, key=lambda item: item.name):
            if not (member.isdir() or member.isfile()):
                raise ValueError(f"Unexpected archive entry {member.name}")
            member.mtime = epoch
            member.uid = member.gid = 0
            member.uname = member.gname = ""
            member.pax_headers = {}
            dest.addfile(member, src.extractfile(member) if member.isfile() else None)
    path.write_bytes(gzip.compress(result.getvalue(), mtime=epoch))


def build(source, packages, epoch):
    """Build a wheel from each source distribution, leaving the snapshot pristine."""
    with TemporaryDirectory() as tmp:
        for name, directory in PROJECTS.items():
            root = Path(tmp)/name
            shutil.copytree(source/directory, root)
            subprocess.run([sys.executable, "-m", "build", "--no-isolation", "--outdir", packages],
                           cwd=root, check=True)
    versions = {}
    for path in packages.glob("*.tar.gz"):
        normalized_sdist(path, epoch)
    for path in packages.glob("*.whl"):
        with ZipFile(path) as wheel:
            if any("tools" in Path(name).parts for name in wheel.namelist()):
                raise ValueError(f"Source-only tools in {path.name}")
            meta, = (p for p in wheel.namelist() if p.endswith(".dist-info/METADATA"))
            info = BytesParser().parsebytes(wheel.read(meta))
            versions[info["Name"]] = info["Version"]
            stem = info["Name"].replace("-", "_") + "-" + info["Version"]
            if not (packages/(stem+".tar.gz")).is_file():
                raise ValueError(f"Missing source distribution for {stem}")
    if set(versions) != set(PROJECTS) or len(list(packages.iterdir())) != 2 * len(PROJECTS):
        raise ValueError("Expected one source distribution and one wheel per project")
    return versions


def archive(folder, name, epoch, dest):
    """Make a portable zip with a digest for every payload file and for the zip itself."""
    def files():
        return sorted(p for p in folder.rglob("*") if p.is_file())

    sums = "".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(folder).as_posix()}\n"
                   for p in files())
    (folder/"SHA256SUMS").write_text(sums, encoding="utf-8")
    dest.mkdir(exist_ok=True, parents=True)
    output = dest/(name+".zip")
    digest = output.with_suffix(".zip.sha256")
    if output.exists() or digest.exists():
        raise FileExistsError(f"Use a new output directory to preserve {output.name}")
    with ZipFile(output, "x") as z:
        for path in files():
            entry = ZipInfo(name+"/"+path.relative_to(folder).as_posix(), time.gmtime(epoch)[:6])
            entry.external_attr = 0o100644 << 16
            z.writestr(entry, path.read_bytes(), compress_type=ZIP_DEFLATED)
    digest.write_text(f"{sha256(output.read_bytes()).hexdigest()}  {output.name}\n", encoding="utf-8")
    print(f"Verified release {output}\n{digest.read_text().strip()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"dist", help="Destination for archive and checksum")
    parser.add_argument("--wheelhouse", type=Path, help="Use local NumPy and SciPy wheels without indexes")
    args = parser.parse_args()
    commit = git("rev-parse", "HEAD").decode().strip()
    epoch = int(git("show", "-s", "--format=%ct", commit))
    os.environ.update(SOURCE_DATE_EPOCH=str(epoch), PYTHONDONTWRITEBYTECODE="1",
                      OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    os.environ.pop("PYTHONPATH", None)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)/"release"
        source, packages = folder/"source", folder/"packages"
        packages.mkdir(parents=True)
        with ZipFile(io.BytesIO(git("archive", "--format=zip", commit))) as snapshot:
            snapshot.extractall(source)
        print(f"Building from {commit}", flush=True)
        versions = build(source, packages, epoch)
        check_installs(source, packages, versions, args.wheelhouse)
        # Keep the entry point short and its links relative to the extracted zip.
        notes = (source/"RELEASE.md").read_text(encoding="utf8")
        start, separator, _ = notes.partition("<!-- end quick start -->")
        if not separator:
            raise ValueError("Missing end of the release quick start")
        links = ("See the [Adaptive Kinship guide](source/adaptive_kinship/README.md) for "
                 "the evidence and its limits, or the [release notes](source/RELEASE.md) "
                 "for network searches and other examples.\n")
        (folder/"README.md").write_text(start+links, encoding="utf8")
        (folder/"SOURCE.txt").write_text("git "+commit+"\n"+"".join(
            f"{name}=={value}\n" for name,value in sorted(versions.items())), encoding="utf-8")
        name = (f"genetic-network-discovery-{versions['genetic-network-discovery']}"
                f"-kinship-{versions['genetic-kinship']}-adaptive-{versions['adaptive-kinship']}")
        archive(folder, name, epoch, args.out)


if __name__ == "__main__":
    main()
