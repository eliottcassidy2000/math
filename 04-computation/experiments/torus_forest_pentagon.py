"""Replay the marked 3-4-5 pentagon. Python 3.10+, standard library.

No Hamiltonian totals. The only tournament invariants tested are c3,c5 parities.
"""
from collections import Counter
from itertools import combinations
from math import isqrt

OLD = tuple(range(1, 13))
PINS = (16, 17, 18)
V = OLD + PINS
B = (4, 5, 11, 12)
CYCLE = [(5, 16), (16, 9), (9, 7), (7, 18), (18, 5)]
OMIT = [(0, 4), (1, 4), (2, 4), (0, 2), (0, 3)]  # O R T U R'
FIXED = [(10, 6), (6, 3), (3, 1), (1, 8), (8, 17),
         (12, 4), (4, 5), (5, 11), (2, 7)]


def edges(pair):
    return FIXED + [e for i, e in enumerate(CYCLE) if i not in pair]


def square(a):
    return isqrt(a)**2 == a


def det(m):
    a = [r[:] for r in m]
    d = sign = 1
    for i in range(len(a)-1):
        if not a[i][i]:
            j = next((j for j in range(i+1, len(a)) if a[j][i]), None)
            if j is None:
                return 0
            a[j], a[i] = a[i], a[j]
            sign *= -1
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                q, r = divmod(a[i][i]*a[j][k] - a[j][i]*a[i][k], d)
                assert r == 0
                a[j][k] = q
        d = a[i][i]
    return sign*a[-1][-1]


def matching(E):
    return [sum(len({v for e in M for v in e}) == 2*i
                for M in combinations(E, i)) for i in range(8)]


def forest_audit():
    actual = {e for e in combinations(V, 2) if square(sum(e))}
    assert actual == {tuple(sorted(e)) for e in edges(OMIT[0])}
    med = set()
    for b in B:
        for r in (16, 18):
            for i in range(1, r-b+1):
                j, rem = divmod(r-b, i)
                if not rem and j > i and (j-i) % 2 == 0:
                    m = ((j-i)//2)**2 - b
                    if m > 0:
                        med.add((b, m, r))
    assert med == {(5, 20, 16), (5, 31, 18)}
    print("All positive mediators", sorted(med))
    print("omitted edges, pinned determinant magnitude, number of binary reads, matching sum")
    polys = {}
    for pair in combinations(range(5), 2):
        E = edges(pair)
        d = abs(det([[int(v == i)-int(v == j) for v in OLD] for i, j in E]))
        assert d == int(len({0, 4}.intersection(pair)) == 1)
        read = Counter(tuple(((x >> (i-1)) ^ (x >> (j-1))) & 1
                             for i, j in E) for x in range(4096))
        assert len(read) == 2**(11+d) and set(read.values()) == {2-d}
        P = polys[pair] = matching(E)
        for t in (1, 2):
            K = [[int(i == j) + t*(int((i, j) in E)-int((j, i) in E))
                  for j in V] for i in V]
            assert det(K) == sum(c*t**(2*k) for k, c in enumerate(P))
        print(pair, d, len(read), sum(P))
    assert polys[OMIT[0]] == polys[OMIT[-1]]
    assert [sum(polys[q]) for q in (OMIT[0], OMIT[1])] == [455, 364]
    print("P4 to S4 defect",
          [a-b for a, b in zip(polys[OMIT[0]], polys[OMIT[1]])])
    assert all(len(set(i) ^ set(j)) == 2
               for i, j in zip(OMIT, OMIT[1:]+OMIT[:1]))
    # For R->T->U->R' versus R->O->R', T=U as value vectors (x,y,z).
    m = 1597**2
    for x, c, z in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (m-1, 5, m-2)]:
        y = (c+z) % m
        via_long = (x, y, (y-z) % m)
        O = (y, c, z)
        via_short_with_mark = (x, O[0], O[1])
        assert via_long == via_short_with_mark
    print("Marked routes agree on an integral basis modulo", m)


def dot(x, y):
    return (x & y).bit_count() % 2


def mv(A, x):
    return sum(dot(row, x) << i for i, row in enumerate(A))


def Q(x):
    return x.bit_count()//2 % 2


def sw(A, x):
    mask = (1 << len(A)) - 1
    return [row ^ x ^ (mask*((x >> i) & 1)) for i, row in enumerate(A)]


def parity(A):
    s = mv(A, (1 << len(A))-1)
    t = mv(A, s)
    return Q(s) ^ ((len(A)//4) % 2), Q(s) ^ Q(t)


def trace_parity(A, k):
    # An odd-length 3- or 5-step closed walk in a tournament is a simple cycle.
    n = len(A)
    m = [1 << i for i in range(n)]
    for _ in range(k):
        y = [0]*n
        for i, row in enumerate(A):
            for j, r in enumerate(m):
                if row & (1 << j):
                    y[i] ^= r
        m = y
    return sum((v >> i) & 1 for i, v in enumerate(m)) % 2


def tournament_audit():
    b = sum(1 << (i-1) for i in B)
    for n, edited in [(15, False), (15, True), (16, False), (18, False)]:
        one = (1 << n)-1
        A = [one ^ ((2 << i)-1) for i in range(n)]
        if edited:
            A[3] ^= 1 << 10
            A[10] ^= 1 << 3
        s, eps = mv(A, one), n//2 % 2
        t, ell = mv(A, s), dot(s, b)
        hist = Counter()
        for x in range(4096):
            if x & 8:
                continue
            L, R = sw(A, x), sw(A, x ^ b)
            l, r = parity(L), parity(R)
            if x in (0, 1, 17, 501, 2048, 4087):
                for M in (L, R):
                    assert parity(M) == tuple(trace_parity(M, k) for k in (3, 5))
            d3, d5 = l[0] ^ r[0], l[1] ^ r[1]
            hist[d3, d5] += 1
            if n % 2:
                h = mv(A, b) ^ (eps*b) ^ (ell*one)
                tx = t ^ mv(A, x) ^ (dot(x, one)*s) ^ (eps*x) ^ (dot(x, s)*one)
                assert d3 == ell ^ dot(x, b)
                assert d3 ^ d5 == Q(h) ^ dot(tx, h)
            else:
                z = ell ^ dot(t, b) ^ (dot(x, one)*ell) ^ dot(x, b)
                assert (d3, d5) == (0, eps*z)
        print("order", n, "4-11 reversed", edited, "delta(c3,c5)", sorted(hist.items()))


if __name__ == "__main__":
    forest_audit()
    tournament_audit()
