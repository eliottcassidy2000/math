"""Actual prime exceptions to the separated four-run test."""
from itertools import product
from collections import Counter
import numpy as np

from gilbreath_maximum_cuts import initial_gaps


def patterns(h):
    for tail in (1, 3):
        v = (5, 6, 6, 1, 2, tail) if h == 6 else (3, 3, 7, 2, tail)
        yield v
        yield v[::-1]


def merged(w, h):
    g = w
    z = list(range(len(w)))
    while len(g) > 3:
        z = [z[i+(a < b)] for i, (a, b) in enumerate(zip(g, g[1:]))]
        g = tuple(abs(a-b) for a, b in zip(g, g[1:]))
    return g == (4, 1, 4) and z[0] == z[2] and w[z[0]] == h


def wheel(w):
    total = 0
    used = {0}
    for a in w:
        total = (total+a) % 3
        used.add(total)
    return len(used) < 3


def local():
    for h, length in [(6, 6), (7, 5)]:
        tried = 0
        found = set()
        for w in product(range(1, 10), repeat=length):
            if h not in w or not wheel(w):
                continue
            tried += 1
            if merged(w, h):
                found.add(w)
        assert found == set(patterns(h))
        print("mod-three probe", h, tried, len(found))


def census(n):
    g = initial_gaps(n)
    print("gap count and final prime", n, 3+2*int(g.sum()))
    for h in (6, 7):
        # Independent direct scan of both endpoints and all parent choices.
        a = g.copy()
        z = np.arange(n, dtype=np.int32)
        for _ in range(9-h):
            z = np.where(a[1:] > a[:-1], z[1:], z[:-1])
            a = np.abs(np.diff(a))
        ids = np.flatnonzero((a[:-2] == 4) & (a[1:-1] == 1) & (a[2:] == 4)
                             & (z[:-2] == z[2:]) & (g[z[:-2]] == h))
        counts = Counter(tuple(g[i:i+12-h].tolist()) for i in ids)
        # Core lengths are T+3 (six for 6, five for 7).
        assert set(counts) == set(patterns(h))
        for w in patterns(h):
            pos = [i for i in ids if tuple(g[i:i+len(w)]) == w]
            first = 3+2*int(g[:pos[0]].sum())
            print(w, counts[w], first)
        assert len(ids) == (27 if h == 6 else 450)


if __name__ == "__main__":
    local()
    census(4000000)
