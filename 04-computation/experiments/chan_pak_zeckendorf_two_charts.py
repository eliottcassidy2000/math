"""Exact checks for the two golden ends of paired tournament counts."""
from fractions import Fraction as Q
from math import isqrt


def cost(u):
    ans = 0
    while u:
        if not u & 1:
            ans += u//2 + (u//2 & 1)
        u //= 2
    return ans


def heights(u):
    f = cost(u)
    return 31+22*u+9*f, 37+27*u+11*f+(u & 1)


def inverse(a, p):
    found = []
    for e in (0, 1):
        u = 8+9*p-11*a-9*e
        f = 27*(a-31)-22*(p-37-e)
        if u >= 0 and u % 2 == e and cost(u) == f:
            found.append(u)
    return found


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def descend(a, b, target):
    lo, hi = Q(1), Q(4, 3)
    c, d = a-Q(2*b, 3), Q(a)
    for _ in range(32):
        x, y = hi/lo-1, d/c-1
        assert y >= x/(4+2*x) and x >= y/(4+y)
        if y <= x/(1+x/2):
            if target <= (lo+hi)*d/2:
                hi = (lo+hi)/2
            else:
                lo = (lo+3*hi)/4
        elif target <= hi*(3*c+d)/4:
            d = (3*c+d)/4
        else:
            c = (c+d)/2
        assert lo*c <= target <= hi*d


def main():
    hits = []
    for u in range(1, 2**18):
        if u & (2*u):
            continue
        a, p = heights(u)
        assert inverse(a, p) == [u]
        if prime(a) and prime(p):
            hits.append((u, a, p))
    assert len(hits) == 150 and hits[0] == (148, 4421, 5419)
    for s in range(1, 5):
        n = 1 << s
        occupied = {(u-8+9*(u % 2)) % n for u in range(n) if not u & (2*u)}
        assert set(range(0, n, 2))-occupied == (set() if s < 4 else {4, 14})
        actual = {(u % 2, *[h % n for h in heights(u)])
                  for u in range(1, 2**18) if not u & (2*u)}
        expected = set()
        for a in range(1, n, 2):
            for p in range(1, n, 2):
                for e in (0, 1):
                    u = (8+9*p-11*a-9*e) % n
                    if not u & (2*u):
                        expected.add((e, a, p))
        assert actual == expected
    for a, b in ((1, 1), (10, 1), (31, 9), (38, 11), (24, 5)):
        for k in range(101):
            target = (a-Q(2*b, 3))*(100-k)/100+Q(4*a*k, 300)
            descend(a, b, target)
    print("Prime pairs", len(hits), "first", hits[0])


if __name__ == "__main__":
    main()
