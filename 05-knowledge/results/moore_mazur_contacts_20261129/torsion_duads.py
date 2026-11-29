"""Five-of-fifteen torsion markings in the equal-degree-parity model of K6."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, floor, factorial

DUADS = list(combinations(range(6), 2))
STARS = [{e for e in DUADS if i in e} for i in range(6)]
PENTAGON = {(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)}


def disjointness(sites):
    return frozenset((i, j) for i, j in combinations(range(len(sites)), 2)
                     if set(sites[i]).isdisjoint(sites[j]))


def census(edges):
    neighbors = [0] * 10
    for i, j in edges:
        neighbors[i] |= 1 << j
        neighbors[j] |= 1 << i
    triangles = sum((neighbors[i] & neighbors[j]).bit_count() for i, j in edges) // 3
    squares = sum(comb((a & b).bit_count(), 2) for a, b in combinations(neighbors, 2)) // 2
    return len(edges), triangles, squares


def switches(edges):
    for (a, b), (c, d) in combinations(sorted(edges), 2):
        if len({a, b, c, d}) < 4:
            continue
        for replacement in [((a, c), (b, d)), ((a, d), (b, c))]:
            added = frozenset(tuple(sorted(e)) for e in replacement)
            if added.isdisjoint(edges):
                yield edges.difference({(a, b), (c, d)}) | added


def classify():
    counts = Counter()
    blockers = []
    for chosen in combinations(DUADS, 5):
        deleted = set(chosen)
        degree = [len(star & deleted) for star in STARS]
        actual = census(disjointness([e for e in DUADS if e not in deleted]))
        if actual[1] == 0:
            blockers.append(deleted)
        if len({d % 2 for d in degree}) == 1:
            counts[tuple(sorted(degree)), actual] += 1
    assert len(blockers) == 6 and all(star in blockers for star in STARS)
    assert sorted(counts.values()) == [6, 72, 90]
    return counts


def repair():
    remaining = [e for e in DUADS if e not in PENTAGON]
    g = frozenset((i, j) for i, j in disjointness(remaining) if (5 in remaining[i]) != (5 in remaining[j]))
    edits = [
        (((0, 5), (1, 9)), ((0, 1), (5, 9))),
        (((0, 1), (4, 7)), ((0, 7), (1, 4))),
        (((0, 7), (4, 8)), ((0, 4), (7, 8))),
    ]
    # All one- and two-switch boards, including triangle/square-increasing intermediates.
    first = set(switches(g))
    second = set().union(*(set(switches(board)) for board in first))
    assert all(census(board)[1:] != (0, 0) for board in first | second)
    states = [census(g)]
    for old, new in edits:
        assert set(old) <= g and g.isdisjoint(new)
        g = g.difference(old) | set(new)
        states.append(census(g))
    assert states == [(15, 0, s) for s in (5, 3, 2, 0)]
    return len(first), len(second), states


def arithmetic():
    # Harron-Snowden's height exponent 1/d, followed by Dujella's record lower bound.
    data = {
        '1': (Fraction(5, 6), 32), '2': (Fraction(1, 2), 22),
        '3': (Fraction(1, 3), 15), '4': (Fraction(1, 4), 13),
        '5': (Fraction(1, 6), 10), '6': (Fraction(1, 6), 10),
        '7': (Fraction(1, 12), 6), '8': (Fraction(1, 12), 6),
        '9': (Fraction(1, 18), 4), '10': (Fraction(1, 18), 4),
        '12': (Fraction(1, 24), 4), '2x2': (Fraction(1, 3), 15),
        '2x4': (Fraction(1, 6), 10), '2x6': (Fraction(1, 12), 6),
        '2x8': (Fraction(1, 24), 3),
    }
    gaps = {name: 2 * (1 + floor(24 * exponent)) - record
            for name, (exponent, record) in data.items()}
    assert {name: x for name, x in gaps.items() if x} == {
        '1': 10, '2': 4, '3': 3, '4': 1, '2x2': 3, '2x8': 1}
    return sorted(k for k, v in gaps.items() if v == 0)


if __name__ == '__main__':
    print('Triples (degree sequence, (pairs, triangles, squares), multiplicity)')
    for (degrees, values), count in sorted(classify().items()):
        print(degrees, values, count)
    print('Inequivalent labelings:', factorial(2) * factorial(3)**2 * factorial(4))
    print('First/second layers and monotone path:', repair())
    print('Record equals twice model bound:', arithmetic())
