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
    discovery, kinship, adaptive = "genetic-network-discovery", "genetic-kinship", "adaptive-kinship"
    local = {name:next(packages.glob(name.replace("-", "_")+"-*.whl")) for name in versions}
    if wheelhouse is None:
        wheelhouse = packages.parent.parent/"dependencies"
        subprocess.run([sys.executable, "-m", "pip", "download", "--only-binary=:all:",
                        "--dest", wheelhouse, "numpy>=1.23", "scipy>=1.9"], check=True)
    indexes = ["--no-index", "--find-links", packages, "--find-links", wheelhouse.resolve()]
    specs = {
        "discovery": ([local[discovery]], {discovery}),
        "kinship": ([local[kinship]], {kinship}),
        "adaptive": ([local[adaptive]], {adaptive}),
        "both": ([str(local[discovery])+"[kinship]"], {discovery, kinship}),
        "network-extra": ([str(local[kinship])+"[network]"], {discovery, kinship}),
        "all": (list(local.values()), {discovery, kinship, adaptive}),
    }
    for mode, (spec, installed) in specs.items():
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
            run(*pip, "install", "--only-binary=:all:", *indexes, *spec)
            run(*pip, "check")
            for name, commands in ((discovery, ("genetic-network", "genetic-network-pedigrees",
                                                "genetic-network-lineages", "genetic-network-loci")),
                                   (kinship, ("genetic-kinship",)),
                                   (adaptive, ("adaptive-kinship",))):
                expected = name in installed
                for command in commands:
                    program = bin_dir/command
                    check(program.is_file() == expected, command)
                    if expected:
                        check(run(program, "--version") == name+" "+versions[name], command+" version")
            for name, module in ((discovery, "genetic_network"), (kinship, "genetic_kinship"),
                                 (adaptive, "adaptive_kinship")):
                if name not in installed:
                    run(python, "-I", "-c", "from importlib.util import find_spec; "
                        f"assert find_spec('{module}') is None")
            if adaptive not in installed:
                run(python, "-I", "-c", "from importlib.util import find_spec; assert find_spec('scipy') is None")
            if mode in ("discovery", "both"):
                shutil.copytree(source/"tests", work/"tests")
                run(python, "-B", "-m", "unittest", "tests.test_identity", "tests.test_intervals",
                    "tests.test_pedigrees", "tests.test_chronology",
                    "tests.test_lineages.LineageSearchTest", "tests.test_lineages.TransmissionTest")
            if mode == "discovery":
                run(python, "-I", "-c", "from importlib.util import find_spec; assert find_spec('numpy') is None")
                panel = source/"applications/jewish/update/outputs/panel.jsonl"
                report = json.loads(run(bin_dir/"genetic-network", "place", panel, "B0010").splitlines()[0])
                check(report["release"] == "1d1d1467c24e5b0c23fbb3c11ea58d5002daaccfb5bf2b55ecd263216daf9c5a"
                      and report["routes"] == 5 and report["origins"] == 5, "Public placement")
                run(bin_dir/"genetic-network-pedigrees", panel, "--chains", "--out", work/"paths")
                check((work/"paths/candidates.tsv").stat().st_size > 0, "Chain report")
                loci = json.loads(run(bin_dir/"genetic-network-loci", panel, "--junctions", "2",
                                      "--out", work/"inventory"))
                check(loci["junctions"] == 2 and loci["recurrences"] == 0, "Partner changes")
                check((loci["measured"], loci["pairs"], loci["triples"], loci["screened"]) == (139,139,1,0),
                      "Public locus inventory")
                example = source/"examples/lineages"
                lineage = json.loads(run(bin_dir/"genetic-network-lineages", example/"east.jsonl",
                                         example/"east-calls.jsonl", "--start", "P", "--backward",
                                         "--out", work/"lineages"))
                check(lineage["matched_people"] == 2 and lineage["groups"] == 1, "Y lineage search")
            if mode == "adaptive":
                shutil.copytree(source/"adaptive_kinship/tests", work/"checks")
                run(python, "-I", "-B", "-m", "unittest", "discover", "-s", "checks")
            if mode in ("kinship","both"):
                shutil.copytree(source/"genetic_kinship/tests", work/"checks")
                run(python, "-I", "-B", "-m", "unittest", "discover", "-s", "checks")
                run(python, "-IB", source/"examples/reconstruct_parent.py")
            if mode in ("network-extra", "all"):
                run(python, "-I", "-c", "from genetic_kinship.network import run")
                run(python, "-IB", source/"examples/locus_review.py", "locus-demo")
                run(python, "-IB", source/"examples/breakpoint_review.py", "partners")
            if mode == "all":
                run(python, "-I", source/"adaptive_kinship/tests/synthetic_panel.py", "demo")
                run(bin_dir/"adaptive-kinship", "stability", "--roster", "demo/panel.tsv",
                    "--archive", "demo/panel.npz", "--snp", "demo/markers.snp", "--out", "repeat")
                check((work/"repeat/implementation.tsv").read_bytes() ==
                      (source/"adaptive_kinship/implementation.tsv").read_bytes(), "Adaptive implementation")
                run(python, "-I", source/"adaptive_kinship/tests/synthetic_panel.py", "--family", "family")
                run(bin_dir/"adaptive-kinship", "first-degree", "--roster", "family/panel.tsv",
                    "--archive", "family/panel.npz", "--snp", "family/markers.snp",
                    "--pair", "S08", "S10", "--pair", "S10", "S11", "--out", "review")
                review = (work/"review/summary.tsv").read_text()
                check("\tparent_child\t" in review and "\tsiblings\t" in review, "First-degree review")
                run(python, "-IB", source/"examples/research_workflow.py", "workflow")
                for stage in ("screen", "stability", "background"):
                    check((work/"workflow"/stage/"implementation.tsv").read_bytes() ==
                          (source/"adaptive_kinship/implementation.tsv").read_bytes(), "Adaptive implementation")
