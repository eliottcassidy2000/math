"""Petersen supports in the specified ten-vertex 13,963 tournament."""
from collections import Counter
from itertools import combinations, permutations

WITNESS = (42, 108, 113, 724, 899, 472, 913, 775, 527, 39)
SHARP = (402, 900, 841, 851, 166, 143, 51, 844, 624, 113)
DUADS = list(combinations(range(5), 2))
EDGES = [(i, j) for i, j in combinations(range(10), 2)
         if set(DUADS[i]).isdisjoint(DUADS[j])]


def labels():
    # Fix the pair carrying tournament label 0. Permuting the three unused
    # letters orders one arm. Swapping its two ends accounts for the last bit.
    for first in combinations(range(1, 10), 3):
        unused = set(range(1, 10)).difference(first)
        for remaining in permutations(sorted(unused)):
            if first[0] < min(remaining[:3]):
                yield (0, *first, *remaining)


def wedges(rows, label):
    nbr = [0] * 10
    for i, j in EDGES:
        u, v = label[i], label[j]
        nbr[u] |= 1 << v
        nbr[v] |= 1 << u
    score = balanced_sites = 0
    for v in range(10):
        out = nbr[v] & rows[v]
        inward = nbr[v] ^ out
        balanced_sites += bool(out and inward)
        while out:
            bit = out & -out
            score += (inward & rows[bit.bit_length() - 1]).bit_count()
            out ^= bit
    return score, balanced_sites


def marked_orbit(rows):
    images = set()
    for pi in permutations(range(5)):
        f = [DUADS.index(tuple(sorted((pi[a], pi[b])))) for a, b in DUADS]
        image = [0] * 10
        for i, j in permutations(range(10), 2):
            if rows[i] & (1 << j):
                image[f[i]] |= 1 << f[j]
        images.add(tuple(image))
        images.add(tuple(r ^ (1023 ^ (1 << i)) for i, r in enumerate(image)))
    return images


if __name__ == '__main__':
    best = []
    hist = Counter()
    for label in labels():
        score, balanced = wedges(WITNESS, label)
        hist[score] += 1
        if score == 19:
            assert balanced == 10
            best.append(label)
    assert sum(hist.values()) == 30_240 and max(hist) == 19 and len(best) == 3
    assert wedges(SHARP, tuple(range(10))) == (20, 10)
    orbit = marked_orbit(SHARP)
    assert len(orbit) == 240
    print('Wedge score histogram', sorted(hist.items()))
    print('Three top labelings', best)
    print('Sharp orbit size', len(orbit))
