"""Finite tests for the two offset arguments and the first-failure payment."""
from bisect import bisect_left
from itertools import combinations, product
from math import gcd, isqrt


def require(test, *data):
    if not test:
        raise AssertionError(data)


def D(row):
    return tuple(abs(a-b) for a, b in zip(row, row[1:]))


def layers(word):
    rows = [word]
    while len(rows[-1]) > 1:
        rows.append(D(rows[-1]))
    return rows


def prime_list(n):
    p = bytearray([1]) * (n + 1)
    for i in range(2, isqrt(n)+1):
        if p[i]:
            p[i*i:n+1:i] = bytes((n-i*i)//i+1)
    return tuple(i for i in range(3, n+1) if p[i])


def test_banks():
    # Short progressions with exits at either extreme, including nonunits.
    cnt = 0
    for m in range(2, 15):
        for a in range(1, m):
            for body in product(range(3), repeat=5):
                w = (a,) + tuple(m*b for b in body)
                for x in (w, w[::-1]):
                    for y in layers(x)[:-1]:
                        require(gcd(*D(y)) % m != 0, m, y)
                    cnt += 1
    print("exit words", cnt)

    # Reject any t-subset giving all zeros at depth d+1. Check the
    # deterministic terminal bound in an exhaustive small candidate pool.
    candidates = prime_list(101)[-16:]
    for d in range(3):
        t = 2*(d+2)
        bad = good = 0
        tails = {}
        for idx in combinations(range(len(candidates)), t):
            w = tuple(candidates[i] for i in idx)
            rows = layers(tuple(j//2 for j in D(w)))
            if max(rows[d+1]):
                require(all(0 < gcd(*D(y)) < 101 for y in rows[:d+1]), w)
                good += 1
            else:
                bad += 1
                key = idx[:d+2]
                tails[key] = tails.get(key, 0) + 1
        require(max(tails.values(), default=0) <= 2**((d+1)*(d+2)))
        print("depth, good subsets, bad subsets", d, good, bad)


def test_paths():
    cnt = 0
    for n in range(2, 8):
        for suffix in product(range(1, 7), repeat=n-1):
            w = (1,) + suffix
            rows = layers(w)
            wall = [a[0] for a in rows]
            if wall[-1] < 2 or max(wall[:-1]) != 1:
                continue
            s = max(i for i,a in enumerate(wall[:-1]) if a)
            require(rows[s] == (1,)*(n-1-s) + (wall[-1]+1,), w, s)
            i, u = len(rows[s])-1, s
            while u > 0 and min(rows[u-1][i:i+2]) == 0:
                i += int(rows[u-1][i] == 0)
                u -= 1
            require(gcd(*rows[u][n-1-s:]) == wall[-1]+1, w, u)
            cnt += 1
    print("first failures", cnt)


def actual():
    p = prime_list(2000000)
    for d in (1, 3, 6, 12):
        passing = 0
        for j in range(100):
            x = 1000000 + 10000*j
            u = p[bisect_left(p, x):bisect_left(p, x+10000)]
            word = tuple(i//2 for i in D(u))
            for _ in range(d):
                word = D(word)
            if gcd(*D(word)) == 1:
                passing += 1
        require(passing == 100, d, passing)
        print("depth, intervals with unit gcd of pair differences", d, passing)


if __name__ == "__main__":
    test_banks()
    test_paths()
    actual()
