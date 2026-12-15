"""Exact carry alias threshold. Python 3. No dependencies."""
from itertools import product


def ceiling(d):
    """Least h for which d < phi^h, via Lucas numbers."""
    h, a, b = 1, 1, 3
    while d > a or (d == a and h % 2 == 0):
        h, a, b = h + 1, b, a + b
    return h


def strip(x, y):
    """Test |y - x/phi| < 1 by exact arithmetic."""
    if x < 0:
        x, y = -x, -y
    lo, hi = x + 2*y - 2, x + 2*y + 2
    q = 5*x*x
    return (lo < 0 or lo*lo < q) and hi > 0 and hi*hi > q


def widths(w):
    """Bits are read from the low end. Occupied sites are non-adjacent."""
    assert not (w & (w >> 1))
    n = b = 0
    k = [0, 0, 0]
    x = y = 1
    for j in range(w.bit_length()):
        if (w >> j) & 1:
            n += x
            b += y
            k[j % 3] += 1
        x, y = x+y, x
    return n, b, tuple(z % 2 for z in k), tuple(z//2 for z in k)


def check(d, w, v):
    n, b, parity, carry = widths(w)
    n1, b1, parity1, carry1 = widths(v)
    assert (n - n1) % d == (b - b1) % d == 0
    assert parity == parity1 and carry != carry1
    return n, n1


def threshold(d):
    """First width, witnessing masks, and largest number of states for a displacement."""
    assert d >= 2 and d % 2 == 0
    h = ceiling(d)
    limit = 2*h + 1
    base = 2*limit + 1
    best = limit + 1, 0, 0
    peak = 0
    for a, b in product(range(-6, 7), repeat=2):
        x, y = a*d, b*d
        for _ in range(h):
            x, y = x+y, x
        if x <= 0 or not strip(x, y):
            continue
        # An extremizer is (signed count score, first word, second word).
        start = 0, 0, 0
        states = {(x, y, 0, 0, 0): (start, start)}
        for i in range(best[0]-1):
            nxt = {}
            bit = 1 << i
            weight = base**(i % 3)
            for (x, y, prev, prev1, p), (mn, mx) in states.items():
                for s, t in product(range(2-prev), range(2-prev1)):
                    a1, b1 = y-s+t, x-y
                    if not strip(a1, b1):
                        continue
                    z = p ^ ((s^t) << (i % 3))
                    key = a1, b1, s, t, z
                    lo = mn[0]+(s-t)*weight, mn[1]+s*bit, mn[2]+t*bit
                    hi = mx[0]+(s-t)*weight, mx[1]+s*bit, mx[2]+t*bit
                    if key in nxt:
                        lo = min(lo, nxt[key][0])
                        hi = max(hi, nxt[key][1])
                    nxt[key] = lo, hi
                    if not (a1 or b1 or z) and (lo[0] or hi[0]):
                        score, w, v = lo if lo[0] else hi
                        best = min(best, (i+1, w, v))
            peak = max(peak, len(nxt))
            states = nxt
            if not states or best[0] <= i+1:
                break
    m, w, v = best
    assert 2*h-2 <= m <= limit
    check(d, w, v)
    return m, w, v, peak


def words(m):
    prior = []
    layer = [0]
    for i in range(m):
        prior, layer = layer, (layer + [(1 << i)+w for w in prior or [0]])
    return layer


def direct(d):
    """Independent exhaustive search on short legal words."""
    seen = {}
    for w in words(2*ceiling(d)+1):
        n, b, parity, carry = widths(w)
        key = n % d, b % d, parity
        if key in seen and seen[key] != carry:
            return w.bit_length()
        seen[key] = carry
    raise AssertionError(d)


def twelve(d):
    bins = {}
    for w in words(12):
        n, b, parity, carry = widths(w)
        bins.setdefault((n % d, b % d, parity), set()).add(carry)
    sizes = list(map(len, bins.values()))
    return len(sizes), sum(x > 1 for x in sizes), max(sizes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for d in range(2, 102, 2):
        assert threshold(d)[0] == direct(d)
    print("Direct checks for every even modulus from 2 to 100 passed.")
    for d in (2, 5, 10, 20, 25, 50, 100):
        print("12 slots, modulus, bins, ambiguous bins, max carries", d, *twelve(d))
    for r in list(range(1, 13)) + [20, 50, 100]:
        d = 10**r
        m, w, v, peak = threshold(d)
        print("decimal exponent, h, m, m-2h, peak", r, ceiling(d), m, m-2*ceiling(d), peak)
        if r <= 3:
            print("  witness", widths(w), widths(v))
