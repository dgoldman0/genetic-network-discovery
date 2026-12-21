"""Exercise the installed command line tools away from all checkout imports."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import venv


def check(condition, label):
    if not condition:
        raise ValueError(label)


def check_installs(source, packages, versions, wheelhouse):
    discovery, kinship = "genetic-network-discovery", "genetic-kinship"
    local = {name:next(packages.glob(name.replace("-", "_")+"-*.whl")) for name in versions}
    if wheelhouse is None:
        wheelhouse = packages.parent.parent/"dependencies"
        subprocess.run([sys.executable, "-m", "pip", "download", "--only-binary=:all:",
                        "--dest", wheelhouse, "numpy>=1.23"], check=True)
    indexes = ["--no-index", "--find-links", packages, "--find-links", wheelhouse.resolve()]
    specs = {"discovery": local[discovery], "kinship": local[kinship],
             "both": str(local[discovery])+"[kinship]",
             "network-extra": str(local[kinship])+"[network]"}
    for mode, spec in specs.items():
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            env = work/"env"
            venv.EnvBuilder(with_pip=False).create(env)
            bin_dir = env/"bin"
            python = bin_dir/"python"
            pip = [sys.executable, "-m", "pip", "--disable-pip-version-check", "--python", python]
            def run(*cmd):
                return subprocess.run(cmd, cwd=work, check=True, text=True, stdout=subprocess.PIPE,
                                      env={**os.environ, "PYTHONNOUSERSITE":"1"}).stdout.strip()
            print("Testing installation", mode, flush=True)
            run(*pip, "install", "--only-binary=:all:", *indexes, spec)
            run(*pip, "check")
            for name, commands in ((discovery, ("genetic-network", "genetic-network-pedigrees",
                                                "genetic-network-lineages")),
                                   (kinship, ("genetic-kinship",))):
                expected = (mode != "kinship" if name == discovery else mode != "discovery")
                for command in commands:
                    program = bin_dir/command
                    check(program.is_file() == expected, command)
                    if expected:
                        check(run(program, "--version") == name+" "+versions[name], command+" version")
            if mode == "discovery":
                run(python, "-I", "-c", "from importlib.util import find_spec; "
                    "assert find_spec('numpy') is None and find_spec('genetic_kinship') is None")
                panel = source/"applications/jewish/update/outputs/panel.jsonl"
                report = json.loads(run(bin_dir/"genetic-network", "place", panel, "B0010").splitlines()[0])
                check(report["release"] == "1d1d1467c24e5b0c23fbb3c11ea58d5002daaccfb5bf2b55ecd263216daf9c5a"
                      and report["routes"] == 5 and report["origins"] == 5, "Public placement")
                run(bin_dir/"genetic-network-pedigrees", panel, "--chains", "--out", work/"paths")
                check((work/"paths/candidates.tsv").stat().st_size > 0, "Chain report")
                example = source/"examples/lineages"
                lineage = json.loads(run(bin_dir/"genetic-network-lineages", example/"east.jsonl",
                                         example/"east-calls.jsonl", "--start", "P", "--backward",
                                         "--out", work/"lineages"))
                check(lineage["matched_people"] == 2 and lineage["groups"] == 1, "Y lineage search")
            if mode == "kinship":
                run(python, "-I", "-c", "from importlib.util import find_spec; "
                    "assert find_spec('genetic_network') is None")
            if mode in ("kinship","both"):
                shutil.copytree(source/"genetic_kinship/tests", work/"checks")
                run(python, "-I", "-B", "-m", "unittest", "discover", "-s", "checks")
            if mode == "network-extra":
                run(python, "-I", "-c", "from genetic_kinship.network import run")
