"""The common-shift graph on 1 to 4 frames. Optional --nauty checks full orders."""
import argparse
from itertools import product
from math import factorial

ELEMENTS = [0] + [1 << i for i in range(5)] + [
    (1 << i) | (1 << j) for i in range(5) for j in range(i)]


def small(w):
    return w if w.bit_count() <= 2 else w ^ 31


def perm(w, a, b):
    return sum(1 << ((a*i+b) % 5) for i in range(5) if (w >> i) & 1)


def rep(t):
    return min(tuple(perm(w, 1, b) for w in t) for b in range(5))


def change(t, i, w):
    return t[:i] + (w,) + t[i+1:]


def binary_rank(rows):
    basis = {}
    for w in rows:
        while w:
            k = w.bit_length()
            if k not in basis:
                basis[k] = w
                break
            w ^= basis[k]
    return len(basis)


def test(r, nauty):
    reps = [t for t in product(ELEMENTS, repeat=r) if t == rep(t)]
    index = {t: i for i, t in enumerate(reps)}
    n = len(reps)
    adj = {i: set() for i in range(n)}
    rows = []
    for x, t in enumerate(reps):
        row = (r % 2) << x
        for i, w in enumerate(t):
            for j in range(5):
                y = index[rep(change(t, i, small(w ^ (1 << j))))]
                row ^= 1 << y
                if x != y:
                    adj[x].add(y)
        rows.append(row)
    assert all(x in adj[y] for x in adj for y in adj[x])
    assert n == (16**r+4)//5
    rank = binary_rank(rows)
    assert n-2*rank == (4**r + 4*(-1)**r)//5

    def neg_orbits(func):
        g = [index[rep(func(t))] for t in reps]
        assert sorted(g) == list(range(n))
        assert all({g[y] for y in adj[x]} == adj[g[x]] for x in adj)
        left = set(range(n))
        counts = [0, 0]
        while left:
            x = next(iter(left))
            c = []
            while x in left:
                left.remove(x)
                c.append(x)
                x = g[x]
            if len(c) in (2, 4) and c[len(c)//2] in adj[c[0]]:
                counts[len(c)//2-1] += 1
        return counts

    flips = neg_orbits(lambda t: tuple(perm(w, 2, 0) for w in t))
    assert flips == [r*2**(r-1), r*(4**(r-1)-1) - r*(r-1)//2]
    for i in range(r-1):
        assert neg_orbits(lambda t: t[:i] + (t[i+1], t[i]) + t[i+2:]) == [2, 0]
    order = 2 if r == 1 else 5**(r-1)*4*factorial(r)
    if nauty:
        import pynauty
        _, mantissa, exponent, _, _ = pynauty.autgrp(
            pynauty.Graph(n, adjacency_dict={x: sorted(v) for x, v in adj.items()}))
        assert round(mantissa * 10**exponent) == order
    print("r", r, "vertices", n, "edges", sum(map(len, adj.values()))//2,
          "rank", rank, "negative cycles", flips, "predicted |Aut|", order)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--nauty", action="store_true", help="also check orders via pynauty")
    parser.add_argument("--four", action="store_true", help="include 13108 vertices")
    options = parser.parse_args()
    for r in range(1, 5 if options.four else 4):
        test(r, options.nauty)
