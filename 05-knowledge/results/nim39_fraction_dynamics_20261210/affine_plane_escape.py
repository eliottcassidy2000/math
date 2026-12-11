"""Small exact affine-incidence probes for the four-point Nim theorem."""
from itertools import combinations
from functools import reduce
from operator import xor


def signature(points):
    return tuple(((y - x) & -(y - x)).bit_length() - 1
                 for x, y in combinations(points, 2))


def counts(points, modulus):
    scores = []
    for slope in range(1, modulus, 2):
        scores.append(sum(reduce(xor, ((slope*x + offset) % modulus for x in points)) == 0
                          for offset in range(modulus)))
    return scores[0], sum(scores)


def first_separation():
    for h in range(2, 5):
        n = 1 << h
        seen = {}
        for points in combinations(range(n), 4):
            if reduce(xor, points):
                continue
            sig = signature(points)
            current = counts(points, n)
            for prior, score in seen.get(sig, []):
                if all(a != b for a, b in zip(current, score)):
                    return h, sig, (prior, score), (points, current)
            seen.setdefault(sig, []).append((points, current))


if __name__ == '__main__':
    result = first_separation()
    assert result is not None and result[0] == 4
    for points, expected in [((0, 3, 5, 6), (4, 16)), ((0, 3, 9, 10), (8, 48))]:
        assert counts(points, 16) == expected
        print(points, signature(points), expected)
    print('first width', result[0])
