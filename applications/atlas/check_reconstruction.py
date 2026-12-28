"""Compare the default model to the pinned Atlas implementation on generated inputs."""
import argparse
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

from genetic_kinship.reconstruction import METHODS, STATES, prepare, reconstruct


# Genetic Pattern Atlas 3ec19a14baeee7f9e6a19f270c3a3574e3b7e329.
COPIES = "e3a72054ebf955d250abcad4cc8ef41c4bb2debb8cece83b3ea964fd4545fa92"


def compare(root):
    path = root / "reconstruction/copies.py"
    if sha256(path.read_bytes()).hexdigest() != COPIES:
        raise ValueError("Unexpected Atlas pilot implementation")
    spec = spec_from_file_location("atlas_copies", path)
    pilot = module_from_spec(spec)
    spec.loader.exec_module(pilot)
    if (pilot.STATES, pilot.METHODS) != (STATES, METHODS):
        raise ValueError("State or comparison order changed")

    rng = np.random.default_rng(420)
    maxima = np.zeros(4)
    for _ in range(40):
        m = int(rng.integers(250, 2600))
        block = np.sort(rng.integers(0, 24, m))
        mid = (block >= 8) & (block < 16)
        donors = rng.integers(0, 4, (3, m))
        donors[0, mid & (rng.random(m) < .85)] = 3
        donors[1:][rng.random((2, m)) < .1] = 3
        flank = rng.integers(0, 4, m)
        flank[mid] = 3
        n = rng.integers(0, 975, m)
        k = rng.binomial(2*n, rng.beta(.4, .4, m)) * .5
        available = rng.random(m) < .75
        fit = reconstruct(prepare(k, n), donors, block)
        result = fit.predict(flank, available=available, minimum=1)

        f = (k + .5) / (n + 1)
        keep = (n >= 10) & (f >= .05) & (f <= .95)
        gap = mid & (donors[0] == 3) & keep
        a, b = donors[1:] != 3
        best = int(np.count_nonzero(gap & b) > np.count_nonzero(gap & a))
        targets = gap & (a | b) & available
        np.testing.assert_array_equal(result.indices, np.flatnonzero(targets))
        if not result.supported or result.best != best:
            raise ValueError("Contributor or coverage changed")
        tx, states = pilot.predict(donors[:, keep], flank[keep], block[keep], f[keep], best, targets[keep])
        copies = pilot.reconstruct(donors[:, keep], block[keep], f[keep]).alleles
        observed = pilot.child_draw(tx, f[targets])
        for i, (actual, expected) in enumerate(((fit.probability, states), (fit.alleles[keep], copies),
                                               (result.transmitted, tx), (result.observed, observed))):
            np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0, equal_nan=False)
            maxima[i] = max(maxima[i], np.max(np.abs(actual - expected)))
    print("Maximum absolute differences across 40 synthetic windows")
    for label, value in zip(("state", "parental copy", "transmission", "recorded draw"), maxima):
        print(f"{label:16} {value:.3g}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--atlas", type=Path, required=True, help="Atlas checkout containing the pilot code")
    compare(cli.parse_args().atlas)
