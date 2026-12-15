"""Exact height records on positive intervals. Use NumPy for the prime test."""
from itertools import product
from math import gcd
from fractions import Fraction

import numpy as np

from gilbreath_maximum_cuts import initial_gaps


def rows(word):
    out = [tuple(word)]
    while len(out[-1]) > 1:
        a = out[-1]
        out.append(tuple(abs(x-y) for x, y in zip(a, a[1:])))
    return out


def score(v):
    q = gcd(*(x-v[0] for x in v))
    if q == 0:
        return q, 0
    d = len(v)-1
    parity = sum((x-v[0])//q for i, x in enumerate(v) if i & ~d == 0) % 2
    return q, parity


def check(word):
    a = rows(word)
    direct = positive = tilted = 0
    cells = count = triggered = 0
    for t in range(1, len(word)):
        for x, h in enumerate(a[t]):
            cells += 1
            last = maximum = 0
            for r in range(t):
                v = a[r][x:x+t-r+1]
                if min(v) == 0:
                    continue
                count += 1
                q, odd = score(v)
                last = q
                if q and odd:
                    assert h % q == 0 and (h//q) % 2 == 1
                    maximum = max(maximum, q)
                    if q >= 2:
                        positive = max(positive, t*t*q)
                        if r*r*max(v) < t*t*q:
                            tilted = max(tilted, t*t*q)
                            triggered += 1
            assert h == last == maximum
            if h >= 2:
                direct = max(direct, t*t*h)
    assert direct == positive == tilted
    return cells, count, triggered


def small():
    totals = [0, 0, 0]
    for length in range(2, 8):
        for word in product(range(1, 5), repeat=length):
            totals = [x+y for x, y in zip(totals, check(word))]
    print("cells / positive cuts / record candidates", totals)
    # A false alarm for the unfiltered maximum. An all-zero later row
    # can come from an earlier positive interval with a large difference gcd.
    word = (1, 4, 1)
    assert score(word) == (3, 0) and rows(word)[-1] == (0,)
    # A candidate that underestimates because of an odd multiple.
    word = (1, 2, 6)
    assert score(word) == (1, 1) and rows(word)[-1] == (3,)


def prime_test():
    n = 1 << 24
    g = initial_gaps(n)
    cap = int(g.max())
    assert 4 <= cap <= 32767
    print("prime endpoint and top cap", 3+2*int(g.sum()), cap)
    g = g.astype(np.int16)
    contacts = []
    best = Fraction(0)
    peaks = []
    t = 0
    while int(g.max()) >= 2:
        # Beyond this front, x > 3t+h-2 and ht/(x+t) < 1/2.
        front = g[:2*cap*(t+1)+1]
        for j in np.flatnonzero(front >= 2):
            x = int(j)
            h = int(front[x])
            assert x >= 3*t+h-2
            if x == 3*t+h-2:
                contacts.append((x, t, h))
            ratio = Fraction(h*t, x+t)
            if ratio > best:
                best, peaks = ratio, []
            if ratio == best:
                peaks.append((x, t, h))
        g = np.abs(np.diff(g))
        t += 1
    print("first binary", t, "contacts", contacts, "best", best, peaks)
    assert contacts == [(21, 7, 2), (22, 7, 3), (23, 7, 4), (24, 8, 2)]
    assert best == Fraction(14, 15) and peaks == [(23, 7, 4)]


if __name__ == "__main__":
    small()
    prime_test()
