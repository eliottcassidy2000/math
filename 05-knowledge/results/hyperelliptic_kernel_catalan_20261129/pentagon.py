"""Enumerate labeled five-site tournaments, signed cells and their Hamilton path counts."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

from section_masks import height, mask, paths

SLOTS = [(i, (i + step) % 5) for step in (1, 2) for i in range(5)]
ARC = {edge: (1 << i, False) for i, edge in enumerate(SLOTS)}
ARC.update({(b, a): (1 << i, True) for i, (a, b) in enumerate(SLOTS)})


def path_requirements(order):
    flipped = unflipped = 0
    for edge in zip(order, order[1:]):
        bit, flip = ARC[edge]
        if flip:
            flipped |= bit
        else:
            unflipped |= bit
    return flipped, unflipped


def increasing_cells(counts):
    """List all coordinate squares and cubes lifting monotone signature faces at gain two."""
    cells = {2: Counter(), 3: Counter()}
    for word, h in enumerate(counts):
        available = [i for i in range(5) if not mask(word) >> i & 1]
        for dimension, by_height in cells.items():
            for directions in combinations(available, dimension):
                for flips in product(*[(i, i + 5) for i in directions]):
                    if all(
                        counts[word ^ sum(1 << j for j in subset)] == h + 2 * size
                        for size in range(1, dimension + 1)
                        for subset in combinations(flips, size)
                    ):
                        by_height[h] += 1
    return cells


if __name__ == "__main__":
    requirements = [path_requirements(p) for p in permutations(range(5))]
    counts = [sum(b & yes == yes and b & no == 0 for yes, no in requirements) for b in range(1024)]
    fibers = [Counter() for _ in range(32)]
    switches = defaultdict(Counter)
    joint = Counter()
    for word, h in enumerate(counts):
        signature = mask(word)
        fibers[signature][h] += 1
        for j in range(10):
            neighbor = word ^ (1 << j)
            if counts[neighbor] != h + 2:
                continue
            if not signature >> (j % 5) & 1:
                switches[signature, j % 5][h] += 1
            if not word >> j & 1 and height(neighbor) == height(word) + 2:
                if paths(mask(neighbor)) == paths(signature) + 2:
                    joint[h] += 1
    for signature, hist in enumerate(fibers):
        assert sum(hist.values()) == 32
        assert sum(h * count for h, count in hist.items()) == 120 + 48 * signature.bit_count()
    assert fibers[0] == {1: 10, 3: 10, 5: 10, 15: 2}
    assert fibers[31] == {9: 10, 11: 10, 13: 10, 15: 2}
    for signature in (0, 1, 3, 5, 7, 11, 15, 31):
        print(format(signature, "05b"), sorted(fibers[signature].items()))
    multiplicities = [sum(values.values()) for values in switches.values()]
    assert (len(switches), min(multiplicities), max(multiplicities)) == (80, 8, 24)
    bases = (1, 3, 9, 11, 13)
    covers = [pair for pair in combinations(bases, 2)
              if all(set(pair).intersection(values) for values in switches.values())]
    assert covers == [(1, 9), (1, 13), (3, 9), (3, 11), (3, 13)]
    assert not any(all(h in values for values in switches.values()) for h in bases)
    assert joint == {3: 5, 9: 5}
    cells = increasing_cells(counts)
    assert cells == {2: {1: 100, 11: 20}, 3: {}}
    print("minimum sets of starting heights:", covers)
    print("coherent lifted squares and cubes:", cells)
    print("simultaneous three-way gains by five-site starting count:", joint)
