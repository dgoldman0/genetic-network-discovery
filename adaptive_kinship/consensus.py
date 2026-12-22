"""A conservative summary of independently oriented, fractional binary trees."""
from itertools import combinations, product

import numpy as np


def consensus(trees, minimum=.75):
    """Stop at a common parent if either child fails to reproduce in any rotation."""
    if len(trees) != 3 or not 0 <= minimum <= 1:
        raise ValueError("Expected three rotations and an overlap fraction in [0,1]")
    branches, result = [], []
    for tree in trees:
        mass = {}
        for j, path in enumerate(tree.paths):
            for width in range(1, len(path)+1):
                key = path[:width]
                mass[key] = mass.get(key, 0.) + tree.membership[:, j]
        branches.append(mass)

    def descend(key, paths):
        weights = [branch[p] for branch, p in zip(branches, paths)]
        mean = np.mean(weights, axis=0)
        entry = dict(path=key, **{f"rotation{k}": p for k, p in enumerate(paths)},
                     mass=round(float(mean.sum()), 6), min_overlap="NA", decision="terminal")
        result.append(entry)
        count = sum(p+"0" in branch for branch, p in zip(branches, paths))
        if count < 3:
            if count:
                entry["decision"] = "missing_split"
            return {key: mean}
        # The first rotation fixes an arbitrary orientation. Compare both ways
        # of orienting each of the other two rotations at this node.
        best = -1
        for second, third in product((0, 1), repeat=2):
            children = [[p+str(b ^ flip) for p, flip in zip(paths, (0, second, third))]
                        for b in range(2)]
            overlaps = []
            for child in children:
                vectors = [branch[p] for branch, p in zip(branches, child)]
                for a, b in combinations(vectors, 2):
                    overlaps.append(np.minimum(a, b).sum()/max(np.maximum(a, b).sum(), 1e-12))
            if min(overlaps) > best:
                best, matched = min(overlaps), children
        entry["min_overlap"] = round(float(best), 7)
        if best < minimum:
            entry["decision"] = "weak_agreement"
            return {key: mean}
        entry["decision"] = "split"
        return {**descend(key+"0", matched[0]), **descend(key+"1", matched[1])}

    leaves = descend("R", ["R"]*3)
    return result, leaves
