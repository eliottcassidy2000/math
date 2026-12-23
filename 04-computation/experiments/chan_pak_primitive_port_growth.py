"""Exact letter and offset certificates for chan-pak-primitive-port-growth.md."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod


def from_edges(edges):
    size = next(n for n in range(4, 9) if n*(n-1) == 2*len(edges))
    rows = [0]*size
    for digit, (i, j) in zip(edges, combinations(range(size), 2)):
        if digit == "0":
            i, j = j, i
        rows[i] |= 1 << j
    return rows


def columns(rows):
    n = len(rows)
    assert all(0 <= r < 1 << n and not (r >> i & 1) for i, r in enumerate(rows))
    assert all(((rows[i] >> j) ^ (rows[j] >> i)) & 1 for i, j in combinations(range(n), 2))
    return [sum(((rows[i] >> j) & 1) << i for i in range(n)) for j in range(n)]


def path_counts(out):
    @lru_cache(None)
    def starts(mask, i):
        rest = mask ^ (1 << i)
        if not rest:
            return 1
        return sum(starts(rest, j) for j in points(out[i] & rest))
    return starts


def points(mask):
    while mask:
        yield (mask & -mask).bit_length()-1
        mask &= mask-1


def profile(rows, contacts):
    end = path_counts(columns(rows))
    start = path_counts(rows)
    allv = (1 << len(rows))-1
    g = sum(start(allv, i) for i in points(allv))
    s = sum(end(allv, i) for i in points(contacts))
    t = sum(start(allv, i) for i in points(allv ^ contacts))
    f = p = q = e = 0
    for a in range(allv+1):
        b = allv ^ a
        left = int(a == 0) + sum(end(a, i) for i in points(a))
        right = int(b == 0) + sum(start(b, i) for i in points(b))
        u = sum(end(a, i) for i in points(a & contacts))
        v = sum(start(b, i) for i in points(b & contacts))
        f += left*right
        p += left*v
        q += (left-u-int(a == 0))*right
        e += u*v
    return g, f, p, q, s, t, e


def join(a, b):
    g, f, p, q, s, t, e = a
    h, m, x, y, z, w, d = b
    return (g*h, f*m, p*m+g*x, q*h+f*y, g*z, t*h,
            h*e+g*d+p*(m-h-y)+s*(h-w))


ONE = [profile([0], tag) for tag in range(2)]


def candidates():
    yield from ONE
    # The remaining dyadic and mixed blocks are tiny. Insert singletons
    # on the two ends of each named core in all indicated quantities.
    for edges in ("100111", "101001111111111", "110011111111110",
                  "110111101111110", "111011111110111",
                  "110001111111111", "111001111111111"):
        rows = from_edges(edges)
        padding = [0, 2, 3, 4] if len(rows) == 4 else [0, 1]
        for tag in range(1 << len(rows)):
            core = profile(rows, tag)
            for length in padding:
                for bits in product(ONE, repeat=length):
                    for cut in range(length+1):
                        letter = core
                        for left in bits[:cut]:
                            letter = join(left, letter)
                        for right in bits[cut:]:
                            letter = join(letter, right)
                        yield letter


def separate(a, b):
    g, f, p, q = a[:4]
    h, m, x, y = b[:4]
    return ((q*h-y*g) % gcd(f, m) != 0 or
            (p+g)*m < x*f or (x+h)*f < p*m)


def certificate():
    letters = []
    for a in sorted(set(candidates()), key=lambda z: (z[1], z[0], z[2], z[3:])):
        if all(separate(a, b) for b in letters):
            letters.append(a)
    counts = Counter((f, g) for g, f, *_ in letters)
    print("letters by (f,g)", dict(counts))
    assert all(separate(a, b) for a, b in combinations(letters, 2))
    assert gcd(prod(z[0] for z in letters), prod(z[1] for z in letters)) == 1
    # Rational certificate that sum f^(-629/500) > 1.
    scale = 10**9
    def lower(f):
        lo, hi = 0, scale
        v = f**629
        w = scale**500
        while hi-lo > 1:
            mid = (lo+hi)//2
            if mid**500*v <= w:
                lo = mid
            else:
                hi = mid
        return lo
    bound = sum(n*lower(f) for (f, g), n in counts.items())
    print("letters", len(letters), "scaled lower bound", bound, "/", scale)
    assert bound > scale
    assert set(counts) == {(2, 1), (32, 5), (128, 5), (256, 5), (256, 19),
                           (272, 23), (296, 23), (512, 5), (512, 19),
                           (544, 23), (592, 23)}


if __name__ == "__main__":
    certificate()
    a = profile([2, 20, 9, 35, 77, 23, 47], 17)
    b = profile([2, 20, 33, 7, 45, 75, 31], 33)
    assert a[:-1] == b[:-1] == (65, 976, 206, 570, 28, 52)
    assert (a[-1], b[-1]) == (40, 42)
    print("neutral pair", a, b)
