"""Integer checks for the circular cut of the comparison expansion."""
from collections import Counter
from math import comb, isqrt
from random import Random


def carries(x, y):
    return x.bit_count() + y.bit_count() - (x + y).bit_count()


def cap(radius):
    for x in range(radius):
        last = isqrt(radius * radius - 1 - x * x)
        for y in range(radius - x, last + 1):
            yield x, y


def layer(radius):
    """Return the one-carry mask as bitsets indexed by excess over chord."""
    p = radius // 2
    rows = []
    for ell in range(p):
        row = 0
        u = ell
        while True:
            if (p + u)**2 + (p + ell - u)**2 < radius**2:
                row |= 1 << u
            if u == 0:
                break
            u = (u - 1) & ell
        rows.append(row)
    return rows


def bracket(depth):
    """Cylinders of depth m with denominator 3**m, using triangle hulls."""
    boundary = [(1, 1)]
    inside = 0
    for m in range(1, depth + 1):
        nxt = []
        inside *= 3
        for a, b in boundary:
            for x, y in ((2*a, 2*b), (2*a + 1, 2*b), (2*a, 2*b + 1)):
                dist = x*x + y*y
                threshold = 4 << (2*m)
                if dist + 2*max(x, y) + 1 <= threshold:
                    inside += 1
                elif dist < threshold:
                    nxt.append((x, y))
        boundary = nxt
    return inside, inside + len(boundary), 3**depth


def check_geometry():
    for radius in range(1, 130):
        live = [(x, y) for x, y in cap(radius) if not x & y]
        assert sum(x+y == radius for x, y in live) == 2**radius.bit_count() - 2
        assert bool(live) == (radius.bit_count() > 1)
    for k in range(1, 11):
        r = 1 << k
        p = r // 2
        rows = layer(r)
        a = isqrt(3*p*p) + 1 - p
        b = (isqrt(7*p*p) - p) // 2 + 1
        assert [bool(row) for row in rows] == [ell < b for ell in range(p)]
        assert all(row.bit_length() == ell + 1 for ell, row in enumerate(rows[:a]))
        assert all(row.bit_length() <= a for row in rows)
        counts = Counter()
        for x, y in cap(r):
            n = carries(x, y)
            counts[n] += 1
            ell = x + y - r
            predicted = x >= p and ell < p and ((rows[ell] >> (x - p)) & 1)
            assert (n == 1) == bool(predicted)
            if k <= 6:
                b = comb(x+y, x)
                assert n == (b & -b).bit_length() - 1
        assert counts[1] == sum(row.bit_count() for row in rows)
        lo, hi, _ = bracket(k-1)
        assert hi == counts[1] and lo <= hi
        print(r, sum(counts.values()), a, counts[1], counts[2], counts[3])


def check_integer_folds():
    rng = Random(39182)
    for r in (2, 4, 8, 16, 32):
        p = r // 2
        rows = layer(r)
        for _ in range(80):
            g = [rng.randrange(64) for _ in range(2*r+1)]
            base = sum((-1)**(2*r-j)*comb(2*r, j)*z for j, z in enumerate(g))
            outside = full = parity = 0
            for d in range(2*r):
                n = 2*r - 1 - d
                for x in range(n+1):
                    y = n - x
                    drop = max(0, g[x] - g[x+1])
                    term = 2*(-1)**y*comb(n, x)*drop
                    full += term
                    if n < r or x*x + y*y >= r*r:
                        outside += term
                    if r <= n < r+p and x >= p and rows[n-r] >> (x-p) & 1:
                        parity ^= drop & 1
                g = [abs(x-y) for x, y in zip(g, g[1:])]
            assert g[0] == base + full
            assert (g[0] - base - outside) % 8 == 4*parity


if __name__ == "__main__":
    print("R cap rank one two three")
    check_geometry()
    check_integer_folds()
    low, high, total = bracket(24)
    assert (low, high, total) == (162387682997, 162387701237, 282429536481)
    print("cylinder bracket", low, high, total, low/total, high/total)

