"""Fano markings and a certified three-dimensional unit-distance realization."""

from collections import Counter
from itertools import combinations, permutations
from math import isqrt


def compose(a, b):
    return tuple(a[k] for k in b)


def inverse(a):
    return tuple(a.index(k) for k in range(len(a)))


def fano_markings():
    labels = range(7)
    squares = {1, 2, 4}
    lines = tuple(frozenset(i for i in labels if (j - i) % 7 in squares) for j in labels)
    group = {}
    markings = set()
    for g in permutations(labels):
        images = [frozenset(g[i] for i in line) for line in lines]
        if all(line in lines for line in images):
            group[g] = tuple(lines.index(line) for line in images)
        if all(i not in lines[g[i]] for i in labels) and all(
            (i in lines[g[j]]) != (j in lines[g[i]]) for i, j in combinations(labels, 2)
        ):
            markings.add(g)
    assert len(group) == 168 and len(markings) == 8
    assert {compose(l, inverse(g)) for g, l in group.items()} == markings
    stabilizers = {m: {g for g, l in group.items() if compose(l, m) == compose(m, g)}
                   for m in markings}
    assert all(len(h) == 21 for h in stabilizers.values())
    shared_flags = set()
    shared_groups = set()
    for m, n in combinations(sorted(markings), 2):
        common = stabilizers[m] & stabilizers[n]
        assert len(common) == 3
        agreements = [(i, m[i]) for i in labels if m[i] == n[i]]
        assert len(agreements) == 1
        shared_flags.update(agreements)
        shared_groups.add(frozenset(common))
    assert len(shared_flags) == len(shared_groups) == 28
    remaining = set(group)
    sizes = []
    while remaining:
        g = next(iter(remaining))
        conjugates = {compose(h, compose(g, inverse(h))) for h in group}
        remaining.difference_update(conjugates)
        sizes.append(len(conjugates))
    assert sorted(sizes) == [1, 21, 24, 24, 42, 56]
    normal_sizes = {1}
    for size in sorted(sizes)[1:]:
        normal_sizes |= {n + size for n in normal_sizes}
    assert {n for n in normal_sizes if 168 % n == 0} == {1, 168}
    print("168 incidence automorphisms, 8 markings, 28 shared order-three groups and flags")


class Interval:
    """Integer endpoints in units of 10^-10, rounded outwards."""

    scale = 10**10

    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi

    @classmethod
    def rational(cls, n, d=1):
        return cls(n * cls.scale // d, -(-n * cls.scale // d))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products) // self.scale, -(-max(products) // self.scale))

    def sqrt(self):
        assert self.lo >= 0
        return Interval(isqrt(self.lo * self.scale), isqrt(self.hi * self.scale) + 1)


def threefold_framework():
    zero, one, half = (Interval.rational(n, d) for n, d in [(0, 1), (1, 1), (1, 2)])
    height = Interval.rational(3).sqrt() * half

    def rotate(point):
        x, y = point
        return -half*x - height*y, height*x - half*y

    def horizontal_norm2(point):
        return sum((v*v for v in point), zero)

    positive, negative = (1, 2, 4), (3, 6, 5)
    yp1 = (Interval.rational(4, 5), Interval.rational(2, 5))
    ym0 = (half*half, half*height)
    u, v = rotate(yp1), rotate(rotate(ym0))
    w = tuple((a+b)*half for a, b in zip(u, v))
    t = (one - half*half*horizontal_norm2(tuple(a-b for a, b in zip(u, v)))).sqrt()
    xs = {0: (zero, zero, height+(one-horizontal_norm2(yp1)).sqrt())}
    ys = {0: (zero, zero, height+t+(one-horizontal_norm2(w)).sqrt())}

    def orbit(shore, labels, point, z):
        for label in labels:
            shore[label] = (*point, z)
            point = rotate(point)

    orbit(xs, positive, (half, zero), zero)
    orbit(xs, negative, w, height+t)
    orbit(ys, (2, 4, 1), yp1, height)
    orbit(ys, negative, ym0, height)
    vertices = [shore[i] for shore in (xs, ys) for i in range(7)]
    counts = Counter()
    for i, j in combinations(range(14), 2):
        d = tuple(a-b for a, b in zip(vertices[i], vertices[j]))
        squared = sum((v*v for v in d), zero)
        assert 7*squared.lo > Interval.scale
        edge = i < 7 <= j and (j-i) % 7 in positive
        if edge:
            # Exact edge equality follows from the orbit constructions in FANO.md.
            assert squared.lo <= Interval.scale <= squared.hi
        else:
            assert (1000*(Interval.scale-squared.hi) > 3*Interval.scale or
                    1000*(squared.lo-Interval.scale) > 3*Interval.scale)
        counts[edge] += 1
    assert counts == {True: 21, False: 70}
    print("14 distinct sites in R^3, 21 prescribed units, all 70 nonedges separated")


if __name__ == "__main__":
    fano_markings()
    threefold_framework()
