"""Create a small synthetic panel with optional first-degree controls."""
import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np


def fixture(folder, *, family=False):
    """Exercise linked, scattered, damage-restricted, low-overlap and ordinary comparisons."""
    folder.mkdir()
    rng = np.random.default_rng(2305)
    n, size = 32, 512
    total = 22 * size
    people = [f"S{i:02d}" for i in range(n)]
    with (folder / "panel.tsv").open("w") as f:
        f.write("genetic_id\tmaster_id\tdamage\n")
        for i, person in enumerate(people):
            f.write(f"{person}\t{person}\t{int(i == n-1)}\n")
    sites = folder / "markers.snp"
    with sites.open("w") as f:
        for i in range(total):
            chrom, j = divmod(i, size)
            cm = (j // 2) * .16 + (j % 2) * .01
            allele = "C" if j % 3 else "G"
            f.write(f"s{i} {chrom+1} {cm/100:.6f} {10000+1000*j} A {allele}\n")
    draws = rng.random((n, total))
    frequencies = rng.uniform(.2, .8, total)
    alleles = draws < frequencies
    g = 2 * alleles.astype(np.uint8)
    g[1, :5*size] = g[0, :5*size]
    scattered = rng.random(total) < .11
    g[3, scattered] = g[2, scattered]
    g[4] = g[5]
    g[-2, 1000:] = 3
    g[-1, :6*size] = g[6, :6*size]
    if family:
        # Two founders and two full siblings. Transmitted parental copies
        # switch in long blocks. Observe only one allele per person.
        founder = rng.random((4, total)) < frequencies
        copies = rng.integers(0, 2, (4, total//256)).repeat(256, axis=1)
        ix = np.arange(total)
        for who, (a,b) in enumerate(((0,1), (2,3), (copies[0],2+copies[1]),
                                      (copies[2],2+copies[3])), 8):
            choice = np.where(rng.random(total)<.5, a, b)
            g[who] = 2*founder[choice,ix]
    packed = np.bitwise_or.reduce(g.reshape(n, -1, 4) << np.array([6, 4, 2, 0], np.uint8), axis=2)
    np.savez(folder / "panel.npz", genetic_id=people, packed_mat=packed,
             snp_sha256=sha256(sites.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--family", action="store_true", help="Include parents S08/S09 and children S10/S11")
    args = parser.parse_args()
    fixture(args.directory, family=args.family)
