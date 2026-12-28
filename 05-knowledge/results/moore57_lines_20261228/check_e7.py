"""Exact local checks for E7.md, Python 3.9 or newer."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb

u = [0, 21, -42, 14, -28, -18, -12, 24]
edges = [(1, 2), (1, 3), (3, 4), (1, 5), (5, 6), (6, 7)]
nbr = {i: set() for i in range(1, 8)}
for a, b in edges:
    nbr[a].add(b)
    nbr[b].add(a)
assert [u[i] + 2 * sum(u[j] for j in nbr[i]) for i in nbr] == [-71] + [0] * 6
signed = tuple(range(-7, 0)) + tuple(range(1, 8))


def allowed(i, j):
    if i == -j:
        return False
    if i * j < 0:
        return True
    x, y = abs(i), abs(j)
    return y not in nbr[x] and not nbr[x] & nbr[y]


def value(block):
    return sum(u[abs(i)] * (1 if i > 0 else -1) for i in block) % 71


blocks = [
    frozenset(g)
    for k in range(1, 15)
    for g in combinations(signed, k)
    if all(allowed(i, j) for i, j in combinations(g, 2))
]
zero = {g for g in blocks if value(g) == 0}
assert len(blocks) == 224
assert zero == {frozenset([2, 7, -5]), frozenset([-2, -7, 5])}
print("Allowed nonempty blocks", len(blocks))
print("Zero blocks", sorted(sorted(g) for g in zero))


@lru_cache(None)
def minimum(s):
    if not s:
        return 0
    i = min(s)
    return min(int(b not in zero) + minimum(s - b) for b in blocks if i in b and b <= s)


best = minimum(frozenset(signed))
assert best == 3
print("One partition minimum", best)

star = {1, 2, 3, 5}
assert all(sum(abs(i) in star for i in b) <= 2 for b in blocks)
partitions = [
    [(5, -1), (1, -3, -6), (2, 7, -5), (3, -4, -7), (4, 6, -2)],
    [(1, -5), (2, -4, -6), (3, 6, -1), (4, 7, -3), (5, -2, -7)],
    [(1, -7), (5, -3), (2, 4, -1), (6, -4, -5), (3, 7, -2, -6)],
    [(3, -5), (7, -1), (1, -2, -4), (4, 5, -6), (2, 6, -3, -7)],
]
seen = set()
weights = []
for partition in partitions:
    assert sorted(i for b in partition for i in b) == list(signed)
    for b in partition:
        assert frozenset(b) in blocks
        for pair in combinations(sorted(b), 2):
            assert pair not in seen
            seen.add(pair)
    weights.append(sum(value(b) != 0 for b in partition))
assert sum(weights) == 4 * 8 - 4 * 3 - len(zero) == 18
print("Four local partitions", weights, "joint minimum", sum(weights))

assert len({value([i]) for i in signed}) == 14
assert (margin := 53 - 3 * (14 + 1) - 3 * 2) == 2
print("Minimum guaranteed plurality margin with outside points", margin)
assert 53 - 7 > 4 * 6
assert Fraction(1, 660) == 1 / Fraction(12 * comb(11, 2))
bounds = []
for t in range(5):
    p = Fraction(0)
    n = 8 - t
    for mutual in range(min(t, 1) + 1):
        for incoming in range(2 - mutual):
            for outgoing in range(2 - mutual):
                ways = comb(t, mutual) * comb(4 - t, incoming) * comb(4 - t, outgoing)
                size = mutual + incoming + outgoing
                p += Fraction(ways, (n + 1) * comb(n, size))
    bound = p + Fraction(2 * comb(4 - t, 2) - 4 * t, 660)
    bounds.append(bound)
    print("Mutual neighbors", t, "first event", p, "adjusted contribution", bound)
assert min(bounds) == Fraction(2, 7) + Fraction(1, 55)
assert 56 * min(bounds) > 17
print("Expected forest labels at least", 56 * min(bounds), "probes", 56 - 18)
