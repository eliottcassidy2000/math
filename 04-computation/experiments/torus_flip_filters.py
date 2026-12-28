"""Replay on undirected edge sets and moments of random orders only."""
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, prod


def signs_and_log():
    s = [Fraction(), Fraction(1)]
    stirling = [1]
    for d in range(1, 10):
        if d >= 2:
            s.append(-sum((s[j]*s[d-1-j] for j in range(1, d-1)), Fraction()) / d)
        t = sum(prod(1 if x < y else -1 for x, y in zip(a, a[1:]))
                for a in permutations(range(d)))
        assert Fraction(t, factorial(d)) == s[d]
        assert (s[d] != 0) == bool(d & 1)
        stirling = [0] + [stirling[j-1]+(j*stirling[j] if j < d else 0)
                          for j in range(1, d+1)]
        assert sum((-1)**(j-1)*factorial(j-1)*stirling[j]
                   for j in range(1, d+1)) == (d == 1)
    print("connected logarithm and signed moments", *s[1:])


def wedge():
    for d in range(2, 9):
        edges = list(combinations(range(d), 2))
        freq = [0, 0, 0]
        # D filter fixes d-1 first. Enumerate every such subset.
        for subset in combinations(edges, d-1):
            deg = [0]*d
            blocks = [1 << i for i in range(d)]
            for x, y in subset:
                deg[x] += 1
                deg[y] += 1
                joined = blocks[x] | blocks[y]
                for j in range(d):
                    if joined >> j & 1:
                        blocks[j] = joined
            connected = blocks[0] == (1 << d)-1
            J = sum(v*(v-1)//2 for v in deg)
            if d <= 6:
                # Direct character evaluation at every incident two-flip move.
                signs = {e: (-1 if e in subset else 1) for e in edges}
                W = sum(signs[e]*signs[f] for e, f in combinations(edges, 2)
                        if set(e) & set(f))
                assert 4*J == d*comb(d-1, 2)-2*(d-2)*sum(signs.values())+W
            if connected:
                assert J == d-2+sum(comb(v-1, 2) for v in deg)
                assert (J == d-2) == (max(deg) <= 2)
            freq[0] += 1
            freq[1] += int(connected and J > d-2)
            freq[2] += int(not connected and J == d-2)
        assert freq[0] == comb(len(edges), d-1)
        if d >= 5:
            assert min(freq[1:]) > 0
        print("order, edge sets, rejected trees, disconnected impostors", d, *freq)


if __name__ == "__main__":
    signs_and_log()
    wedge()
