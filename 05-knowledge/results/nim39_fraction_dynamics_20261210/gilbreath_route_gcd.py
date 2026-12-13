"""Finite witnesses for route gcd, divisibility descent, and their limitations."""
from functools import reduce
from itertools import product
from math import gcd

from gilbreath_nested_staircases import odd_primes


def diff(row):
    return tuple(abs(x - y) for x, y in zip(row, row[1:]))


def rows(row):
    while row:
        yield row
        row = diff(row)


def test_routes():
    count = 0
    for top in product(range(5), repeat=6):
        a = tuple(rows(top))
        for word in product((0, 1), repeat=5):
            left = sum(word)
            common = a[0][left]
            paid = 0
            for j, direction in enumerate(word):
                neighbor = a[j][left + 1 - 2 * direction]
                left -= direction
                common = gcd(common, neighbor)
                paid = gcd(paid, neighbor)
                width = j + 2
                assert common == reduce(gcd, top[left:left+width])
                assert common == gcd(a[j+1][left], paid)
            count += 1
    print("routes with every prefix checked", count)


def test_descent():
    n = 0
    for top in product(range(6), repeat=6):
        a = tuple(rows(top))
        for p in (2, 3, 5):
            run = 0
            longest = 0
            for v in top:
                run = run + 1 if v % p == 0 else 0
                longest = max(longest, run)
            for d in range(longest + 1):
                if d < len(top):
                    assert all(v % p == 0 for v in a[d]) == (longest == len(top))
                    n += 1
    assert diff((1, 4)) == (3,)
    print("divisibility descent tests", n)


def primitive_windows():
    q = odd_primes(100000)
    g = tuple((y-x)//2 for x, y in zip(q, q[1:]))
    # Longest contiguous run whose gcd differs from one on each cut.
    # Gcd of the all-zero word is zero. Keep earliest start per suffix gcd.
    a = g
    for d in range(13):
        live = {}
        longest = (0, 0, 0)
        for i, v in enumerate(a):
            nxt = {v: i}
            for old, start in live.items():
                new = gcd(old, v)
                nxt[new] = min(start, nxt.get(new, i))
            live = {k: s for k, s in nxt.items() if k != 1}
            for k, start in live.items():
                longest = max(longest, (i-start+1, -start, k))
        length, neg_start, k = longest
        start = -neg_start
        assert reduce(gcd, a[start:start+length]) == k != 1
        print("row", d, "longest", length, "start", start, "gcd", k,
              "prime endpoints", q[start], q[start+length+d])
        a = diff(a)


if __name__ == "__main__":
    test_routes()
    test_descent()
    primitive_windows()
