"""Follow the same synthetic people through pair screening, network search and a trio fit."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

import numpy as np

from genetic_network.model import Panel, encode


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def jsonl(path, rows):
    path.write_text("".join(encode(row) + "\n" for row in rows), encoding="utf-8")


def run(module, *args):
    subprocess.run([sys.executable, "-B", "-m", module, *args], check=True)


def prepare(work):
    """Generate one observed allele per person and site, with no missing calls."""
    rng = np.random.default_rng(811)
    people = ["A", "B", "C"] + [f"R{i:02d}" for i in range(32)]
    n = 22 * 512
    chrom, pos = np.divmod(np.arange(n), 512)
    chrom += 1
    bp = 10000 + pos * 1000
    cm = ((pos // 2) * 16 + pos % 2) / 100
    tv = np.arange(n) % 3 != 0

    # Independent loci. A and C each carry a transmitted and an untransmitted
    # copy. Sample one copy per person, including one of B's two inherited copies.
    frequency = rng.uniform(.2, .8, n)
    a, a_other, c, c_other = rng.random((4, n)) < frequency
    a_call = np.where(rng.random(n) < .5, a, a_other)
    b_call = np.where(rng.random(n) < .5, a, c)
    c_call = np.where(rng.random(n) < .5, c, c_other)
    refs = rng.random((32, n)) < frequency
    calls = np.vstack((a_call, b_call, c_call, refs)).astype(np.uint8)

    roster, archive, snp = work/"roster.tsv", work/"panel.npz", work/"markers.snp"
    roster.write_text("genetic_id\tmaster_id\n" + "".join(f"{p}\t{p}\n" for p in people))
    with snp.open("w") as out:
        for k in range(n):
            allele = "C" if tv[k] else "G"
            out.write(f"s{k} {chrom[k]} {cm[k]/100:.6f} {bp[k]} A {allele}\n")
    # Encode each single-allele call as 0 or 2 in the packed panel. Keep
    # the original 0/1 calls for the joint fit.
    dosages = 2 * calls.reshape(len(people), -1, 4)
    packed = np.bitwise_or.reduce(dosages << np.array([6, 4, 2, 0], np.uint8), axis=2)
    np.savez(archive, genetic_id=people, packed_mat=packed,
             snp_sha256=sha256(snp.read_bytes()).hexdigest())
    return people, calls, dict(chrom=chrom, bp=bp, cm=cm, tv=tv)


def screen(work):
    shared = ["--roster", work/"roster.tsv", "--archive", work/"panel.npz",
              "--snp", work/"markers.snp"]
    for mode in ("screen", "stability", "background"):
        cache = (["--cache", work/"checkpoints"] if mode == "background"
                 else ["--moments", work/"moments.npz"])
        run("adaptive_kinship", mode, *shared, *cache, "--out", work/mode)


def review(work, trio):
    """Reproduce a review decision specific to this synthetic cohort."""
    path = work/"stability/pairs.tsv"
    expected = {("A", "B"), ("B", "C")}

    def by_pair(file):
        return {(r["id1"], r["id2"]): r for r in table(file)}

    initial = by_pair(work/"screen/screen.tsv")
    stable = by_pair(path)
    matched = by_pair(work/"background/pairs.tsv")
    if initial.keys() != expected or stable.keys() != expected:
        raise ValueError("Unexpected pairs in the synthetic screen")

    # The outside samples supply reference counts only. Neither screened
    # interval is a supported link. Dates carry no information in this example.
    records = [dict(kind="panel", schema=1, name="Synthetic trio", build="synthetic", min_cm=12)]
    records.extend(dict(kind="person", id=p, assay=p, date="unknown", mean_ce=1000,
                        review="synthetic", root=False, reserved=False) for p in trio)
    jsonl(work/"panel.jsonl", records)
    panel = Panel.read(work/"panel.jsonl")
    source = "stability/pairs.tsv sha256=" + sha256(path.read_bytes()).hexdigest()
    arms = []
    for pair, row in stable.items():
        if (initial[pair]["call"] != "segment" or row["evidence"] != "stable"
                or row["all_n"] != "5632" or matched[pair]["support"] != "limited"
                or row["priority_votes"] != "20" or matched[pair]["matched_peers"] != "16"
                or matched[pair]["matched_ge"] != "0" or matched[pair]["automatic"] != "0"):
            raise ValueError(f"Review the changed synthetic evidence for {pair}")
        arms.append(dict(kind="arm", release=panel.digest, a=row["id1"], b=row["id2"],
                         source=source, evidence="screen_segment", parent="unknown",
                         markers=int(row["all_n"]), detection=None, copy="unknown"))
    jsonl(work/"evidence.jsonl", arms)
    return panel


def find_trio(work, panel):
    run("genetic_network.pedigrees", work/"panel.jsonl", "--evidence", work/"evidence.jsonl",
        "--via", "*", "--out", work/"search")
    candidate, = table(work/"search/candidates.tsv")
    trio = [candidate[k] for k in ("a", "b", "c")]
    if (trio != ["A", "B", "C"] or candidate["measured"] != "0" or panel.links
            or candidate["ab"] != "screen_segment" or candidate["bc"] != "screen_segment"
            or candidate["next"] != "check_AB_BC"):
        raise ValueError("Expected one indirect candidate with two unverified arms")
    return trio


def fit(work, panel, trio, people, calls, markers):
    # Reuse the original, unspaced observations. Exclude the whole family
    # from the reference counts, including both endpoints of the indirect path.
    refs = calls[[p.startswith("R") for p in people]]
    np.savez(work/"observations.npz", **markers, release=panel.digest, people=trio,
             assays=[panel.people[p]["assay"] for p in trio], marker_stage="unspaced",
             calls=calls[[people.index(p) for p in trio]].T,
             ones=(refs == 1).sum(axis=0), zeros=(refs == 0).sum(axis=0))
    run("genetic_kinship", "network", work/"panel.jsonl", "--evidence", work/"evidence.jsonl",
        "--trio", *trio, "--observations", work/"observations.npz", "--out", work/"fit")


def check(work, panel):
    """Check the observations in the guide without imposing family roles on the fit."""
    if Panel.read(work/"panel.jsonl").digest != panel.digest:
        raise ValueError("The search or fit changed the panel")
    screen_summary, = table(work/"screen/summary.tsv")
    if screen_summary["scored"] != "595" or screen_summary["triggers"] != "2":
        raise ValueError("Unexpected synthetic panel coverage")
    summary, = table(work/"fit/summary.tsv")
    if summary["release"] != panel.digest or summary["feasible"] != "70":
        raise ValueError("Expected the original panel and all 70 unconstrained histories")
    views = {r["view"]: r for r in table(work/"fit/assessment.tsv")}
    expected = {"direct": "marker_disagreement", "arms": "ambiguous_degree",
                "joint": "consistent_rank_only"}
    for view, status in expected.items():
        row = views[view]
        if row["status"] != status or row["decision"] != "review_only":
            raise ValueError(f"Unexpected {view} assessment")
    tied = {"branches_1_1", "descent_1_1", "reverse_1_1", "parent_siblings", "separate_1_1"}
    for key in ("top_all", "top_tv"):
        if set(views["arms"][key].split(",")) != tied or views["joint"][key] != "separate_1_1":
            raise ValueError(f"Unexpected synthetic ranking for {key}")
    scores = table(work/"fit/scores.tsv")
    for mode, margin in (("all", 15.11), ("tv", 10.73)):
        losses = sorted(float(r["loss"]) for r in scores
                        if r["view"] == "joint" and r["markers"] == mode)
        if len(losses) != 70 or round(losses[1], 2) != margin:
            raise ValueError(f"Check the reported joint score margin on {mode} markers")
    print("A–B and B–C have screening support. Discovery found one path and no measured links.")
    print("Five histories tie on the two arms. Both joint fits rank A and C as parents of B.")
    print("Review the three views in", work/"fit/assessment.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New directory for the example")
    work = parser.parse_args().out
    work.mkdir(parents=True)
    people, calls, markers = prepare(work)
    screen(work)
    panel = review(work, people[:3])
    trio = find_trio(work, panel)
    fit(work, panel, trio, people, calls, markers)
    check(work, panel)


if __name__ == "__main__":
    main()
