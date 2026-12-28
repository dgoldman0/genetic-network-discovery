"""Compare marker selections on a synthetic window with no central child calls."""
import argparse
from time import perf_counter
import tracemalloc

import numpy as np

from genetic_kinship.reconstruction import FrequencyModel, METHODS, prepare, reconstruct


def window():
    """Generate array inputs for exercising the interface, without simulating a pedigree."""
    rng = np.random.default_rng(987)
    block = np.repeat(np.arange(24), 100)
    m = len(block)
    middle = (block >= 8) & (block < 16)
    n = rng.integers(10, 978, m)
    k = rng.binomial(n, rng.beta(.3, .3, m))
    donors = rng.integers(0, 4, (3, m))
    donors[0, middle] = 3
    flank = np.full(m, 3)
    flank[~middle] = rng.integers(0, 4, (~middle).sum())
    available = middle & (rng.random(m) < .8)
    return k, n, donors, block, flank, available


def compare(k, n, donors, block, flank, available, model):
    pilot = reconstruct(prepare(k, n), donors, block)
    ref = prepare(k, n, mode="extend", model=model)
    frozen = reconstruct(ref, donors, block, fit_mask=ref.common)
    expanded = reconstruct(ref, donors, block)
    full = reconstruct(prepare(k, n, mode="integrated", model=model), donors, block)
    baseline = pilot.predict(flank, available=available)
    fixed = expanded.predict(flank, available=available, target_mask=ref.common)
    projected = frozen.predict(flank, available=available)
    added = expanded.predict(flank, available=available)
    integrated = full.predict(flank, available=available)

    np.testing.assert_array_equal(fixed.indices, baseline.indices)
    np.testing.assert_array_equal(projected.indices, added.indices)
    np.testing.assert_array_equal(integrated.indices, added.indices)
    np.testing.assert_allclose(pilot.probability, frozen.probability, rtol=0, atol=1e-12)
    print("Synthetic observations per window")
    print("selection                  left  center  right")
    for label, result in (("pilot", baseline), ("expanded, common targets", fixed),
                          ("frozen, wider targets", projected), ("expanded", added),
                          ("integrated", integrated)):
        if not result.supported or result.observed.shape != (len(METHODS), len(result.indices)):
            raise ValueError(f"Expected a supported prediction for {label}")
        print(f"{label:25} {result.coverage.left:5} {result.coverage.center:7} {result.coverage.right:6}")


def benchmark(k, n, donors, block, flank, available, model):
    def run():
        start = perf_counter()
        ref = prepare(k, n, mode="integrated", model=model)
        ready = perf_counter()
        fit = reconstruct(ref, donors, block)
        fitted = perf_counter()
        fit.predict(flank, available=available)
        done = perf_counter()
        return ready-start, fitted-ready, done-fitted, done-ready, done-start

    times = np.array([run() for _ in range(50)])
    tracemalloc.start()
    run()
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    print(f"Median of 50 warm runs on {len(block):,} markers, in milliseconds")
    for label, ms in zip(("prepare", "fit", "predict", "fit and predict", "total"),
                         1000 * np.median(times, axis=0)):
        print(f"{label:16} {ms:.2f}")
    print(f"Peak traced allocations for one additional run {peak / 2**20:.2f} MiB")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", action="store_true", help="Time the integrated model")
    args = parser.parse_args()
    data = window()
    # Illustrative settings only. Estimate them on separate calibration data.
    settings = FrequencyModel(error=.02, drift=.02, log_cap=1.)
    compare(*data, settings)
    if args.benchmark:
        benchmark(*data, settings)
