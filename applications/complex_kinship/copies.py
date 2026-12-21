"""Post hoc check of single-marker inheritance in the three added histories."""
from collections import Counter
from fractions import Fraction
from itertools import product

from analysis import EXTRA, HERE, read


def partitions(edges, people):
    """Count joint origins of one randomly sampled copy per person, before error."""
    parents = {}
    for i, (parent, child) in enumerate(edges):
        parents.setdefault(child, []).append((i, parent))

    def origin(person, copy, bits):
        links = parents.get(person, ())
        if copy >= len(links):
            return person, copy  # Distinct founder copy, including any unspecified parent.
        index, parent = links[copy]
        return origin(parent, bits[index], bits)

    counts = Counter()
    # One fair choice per transmission, then one per observed person.
    n = len(edges) + len(people)
    for choices in product((0, 1), repeat=n):
        copies = [origin(person, choices[len(edges) + i], choices)
                  for i, person in enumerate(people)]
        # Label each distinct origin by the first observed person carrying it.
        counts[tuple(copies.index(x) for x in copies)] += 1
    return {key: Fraction(count, 2**n) for key, count in counts.items()}


def main():
    models = {row["name"]: tuple(tuple(e.split(">")) for e in row["edges"].split(","))
              for row in read(HERE / "outputs" / "models.tsv") if row["name"] in EXTRA}
    four = {name: partitions(models[name], "ABCD") for name in EXTRA}
    common = four["brothers"]
    if len(common) != 10 or any(distribution != common for distribution in four.values()):
        raise ValueError("The four-person distributions differ from the expected equality")
    print("Four people, all three histories")
    for pattern, probability in sorted(common.items()):
        print("".join(map(str, pattern)), probability)

    # Hypothetical sampled mother H of D. She already parents both brothers.
    shares = {}
    for name in EXTRA:
        edges = models[name]
        if ("H", "D") not in edges:
            edges += (("H", "D"),)
        five = partitions(edges, "ABCDH")
        shares[name] = sum(p for pattern, p in five.items() if pattern[0] == pattern[4])
    if shares != dict(brothers=Fraction(1, 8), son=Fraction(1, 16), father=0):
        raise ValueError("Unexpected A and H sharing probabilities")
    print("Probability that A and hypothetical H sample the same founder copy")
    for name in EXTRA:
        print(name, shares[name])


if __name__ == "__main__":
    main()
