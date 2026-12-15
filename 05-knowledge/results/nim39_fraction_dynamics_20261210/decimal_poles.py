"""Certificates for DECIMAL-POLES.md, using only the standard library."""
from collections import Counter
from itertools import combinations, product
from math import factorial, prod
from decimal_sheets import histograms, LABEL


def f(x):
    return x*(2*x-1)


def collisions(t, m):
    values = [f(t*u) % m for u in LABEL]
    return [(i, j) for i, j in combinations(range(4), 2)
            if values[i] == values[j]]


def contexts():
    edge = set()
    for k, (num, weight) in enumerate(zip((364, 41, 4, 1, 0),
                                         (4**11, 702593, 129360, 9240, 0)), 1):
        bad = Counter()
        triples = set()
        for h in histograms(11):
            _, a, b, c = h
            t = 3**a * 19**b * 37**c
            pairs = collisions(t, 10**k)
            assert len(pairs) <= 1
            if pairs:
                triples.add((a, b, c))
                bad[pairs[0]] += factorial(11) // prod(map(factorial, h))
                edge.add(pairs[0])
                if k == 4:
                    assert f(t*3) % 10000 == f(t*19) % 10000 == 4701
        assert (len(triples), sum(bad.values())) == (num, weight)
        if k == 3:
            assert triples == {(2+i, 6-2*i, i) for i in range(4)}
        if k == 4:
            assert triples == {(5, 0, 3)}
        print(k, num, weight, dict(bad))
    assert [v for v in product((0, 1), repeat=4)
            if all(v[i] != v[j] for i, j in edge)] == [(0, 1, 0, 1), (1, 0, 1, 0)]


def centers():
    expected = [(1, 3), (1, 3), (81, 23), (81, 23), (1581, 1023), (1581, 11023)]
    for k, (left, right) in enumerate(expected, 1):
        period = 4*5**(k-1)
        reports = {}
        for r in range(1, period, 2):
            t = pow(2, r+period-1, 10**k)
            pairs = collisions(t, 10**k)
            if pairs:
                reports[r] = pairs
            assert not set(pairs).intersection(collisions(4*t, 10**k))
        assert reports == {left: [(0, 3)], right: [(1, 2)]}
        print("places", k, "period", period, "bad classes", reports)


if __name__ == "__main__":
    contexts()
    centers()

