"""Positive-cut chains. Run with python3 -B and NumPy."""
from itertools import product
from math import gcd, lcm
from fractions import Fraction

import numpy as np

from gilbreath_maximum_cuts import initial_gaps
from gilbreath_positive_records import rows, score


def extend_edges(a, edges, b):
    # Only intervals containing a site >= b+1 can qualify.
    for x, first in enumerate(a):
        if not first:
            continue
        q = 0
        m = first
        for y in range(x+1, len(a)):
            if not a[y]:
                break
            m = max(m, a[y])
            q = gcd(q, a[y]-first)
            if not q:
                continue
            if q < b:
                break
            d = y-x
            if d <= edges.get((m, q), 0):
                continue
            i = d
            parity = 0
            while i:
                parity ^= ((a[x+i]-first)//q) & 1
                i = (i-1) & d
            if parity:
                edges[m, q] = d


def bound(edges, G, b):
    # P[M] is the least potential at M for the fixed finite edge set.
    P = [0]*(G+1)
    for (m, q), d in sorted(edges.items()):
        P[m] = max(P[m], d+P[q])
    H = sum((Fraction(1, h) for h in range(b+1, G+1)), Fraction(0))
    A = max((Fraction(m*d, m-q) for (m, q), d in edges.items()), default=0)
    assert max(P) <= A*H
    return max(P), A, A*H


def decompose(a, t, x):
    original_t = t
    chain = []
    while t:
        q = a[t][x]
        for r in range(t-1, -1, -1):
            v = a[r][x:x+t-r+1]
            if min(v):
                break
        assert score(v) == (q, 1)
        m = max(v)
        j = v.index(m)
        chain.append((r, x, t-r, j, m, q))
        t, x = r, x+j
    assert sum(e[2] for e in chain) == original_t
    return x, chain[::-1]


def pivot_test(a, t, x):
    # The signed matrix is triangular even across changing directions.
    start, chain = decompose(a, t, x)
    e = np.eye(t+1, dtype=np.int64)
    tri = [e]
    for i in range(t):
        v = a[i][x:x+t-i+1]
        sign = np.array([1 if u >= w else -1 for u, w in zip(v, v[1:])])
        tri.append(-np.diff(tri[-1], axis=0)*sign[:, None])
    order = [start-x]
    reads = [e[start-x]]
    index = 1
    even = odd = 0
    for r, z, d, j, m, q in chain:
        pivot = tri[r][z+j-x]
        for i in [*range(j-1, -1, -1), *range(j+1, d+1)]:
            order.append(z+i-x+(r if i > j else 0))
            reads.append(tri[r][z+i-x]-pivot)
            index *= q
        if q % 2 == 0:
            even += d
        else:
            odd += 1
    assert sorted(order) == list(range(t+1))
    mat = np.array(reads)[:, order]
    assert np.all(abs(np.diag(mat)) == 1) and not np.triu(mat, 1).any()
    expected = [a[0][start]]
    for r, z, d, j, m, q in chain:
        for i in [*range(j-1, -1, -1), *range(j+1, d+1)]:
            expected.append(a[r][z+i]-m)
            assert expected[-1] % q == 0
    assert list(mat @ np.array([a[0][x+i] for i in order])) == expected
    assert even+odd <= t
    return len(chain), index


def finite():
    n = cells = strict = 0
    for w in range(2, 7):
        for g in product(range(1, 6), repeat=w):
            n += 1
            a = rows(g)
            edges = {}
            for v in a:
                extend_edges(v, edges, 2)
            P, _, _ = bound(edges, max(g), 2)
            actual = 0
            for t in range(1, w):
                for x, h in enumerate(a[t]):
                    if h >= 2:
                        cells += 1
                        pivot_test(a, t, x)
                        actual = t
            assert actual <= P
            strict += actual < P
    print("words / targets / strict bounds", n, cells, strict, flush=True)


def prime(n):
    a = initial_gaps(n)
    G = int(a.max())
    edges = {}
    t = 0
    while int(a.max()) >= 3:
        extend_edges(a.tolist(), edges, 3)
        a = np.abs(np.diff(a))
        t += 1
    P, A, simple = bound(edges, G, 3)
    assert t-1 <= P
    print("N, G, edges, last hot, path, A, harmonic ceiling",
          n, G, len(edges), t-1, P, A, -(-simple.numerator//simple.denominator), flush=True)


def spike(durations, b):
    G = b + len(durations)
    s = sum(durations)
    taps = [0]*s
    t = 0
    for d in durations:
        taps[t] = 1
        t += d
    tail = [sum(taps[j] for j in range(i+1) if not (j & ~i)) % 2
            for i in range(s)]
    a = rows([G]+[z or 2 for z in tail])
    edges = {}
    for v in a:
        extend_edges(v, edges, b)
    assert a[-1] == (b,)
    assert edges == {(G-i, G-i-1): d for i, d in enumerate(durations)}
    P, _, H = bound(edges, G, b)
    assert P == s
    return H == s


def sharpness():
    trials = 0
    for b in [2, 3, 4]:
        for size in range(1, 6):
            for durations in product(range(1, 5), repeat=size):
                spike(durations, b)
                trials += 1
        heights = range(6, b, -1)
        assert spike([lcm(*heights)//h for h in heights], b)
    print("arbitrary durations / harmonic equalities", trials, 3, flush=True)


if __name__ == "__main__":
    finite()
    sharpness()
    for k in (8, 10, 12, 14, 16, 18):
        prime(1 << k)
