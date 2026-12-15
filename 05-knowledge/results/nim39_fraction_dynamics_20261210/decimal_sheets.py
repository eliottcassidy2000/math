"""Exact tests for DECIMAL-SHEETS.md. Run with python3 -B decimal_sheets.py."""
from collections import Counter, defaultdict
from itertools import product
from math import comb, factorial, prod

LABEL = (1, 3, 19, 37)
END = tuple(u % 10 for u in LABEL)


def characters(p):
    x = int(p % 5 in (2, 3))
    v = (p // 2) % 2
    return x, x ^ v, int(p % 8 in (3, 5))


def transport(word):
    low = 0
    for d in word:
        yield d ^ (2 * low * (d % 2))
        low ^= d % 2


def check_words():
    for n in range(8):
        for w in product(range(4), repeat=n):
            v = tuple(transport(w))
            assert tuple(transport(v)) == w
            r, p = 0, 1
            for d, e in zip(w, v):
                assert bool(d) == bool(e)
                r ^= e
                p = p * LABEL[d] % 10
                assert END[r] == p
            # One unknown mark. All other letters give a unit product.
            for d in range(4):
                assert END.index(p * END[d] * pow(p, -1, 10) % 10) == d


def histograms(n):
    for a in range(n + 1):
        for b in range(n + 1 - a):
            for c in range(n + 1 - a - b):
                yield (n - a - b - c, a, b, c)


def law(coeff):
    def poly(t):
        return sum(count * t**s for s, count in enumerate(coeff))

    # For the evaluated degrees here all real and imaginary coordinates
    # are small integers. Use integer pairs to avoid floating point.
    re = im = 0
    for c in reversed(coeff):
        re, im = re - 2 * im + c, im + 2 * re
    out = Counter()
    for t, part in enumerate((re, im, -re, -im)):
        r = poly(3) + (-1)**t * poly(-1) + 2 * part
        assert r % 4 == 0
        for y in range(2):
            s = r // 4 + (t == 0) * (-1)**y * poly(-1)
            assert s % 2 == 0
            out[t % 2, y, t // 2] = s // 2
    return out


def check_histograms():
    buckets = [defaultdict(list) for _ in range(5)]
    by_size = [Counter() for _ in range(13)]
    absolute, joint = Counter(), Counter()
    for h in histograms(12):
        empty, a, b, c = h
        p = 3**a * 19**b * 37**c
        ways = factorial(12) // prod(map(factorial, h))
        for i, bucket in enumerate(buckets):
            bucket[p % 10**(i+1)].append(h)
        bits = a % 2, b % 2, c % 2
        absolute[bits] += ways
        x, y, z = characters(p)
        assert characters(p % 40) == (x, y, z)
        assert characters(p % 20)[:2] == (x, y)
        assert (x, y, z) == ((a+c) % 2, (b+c) % 2, (a+b+c) % 2)
        carry = (END.index(p % 10) // 2) ^ y
        assert carry == comb(a+c, 2) % 2 == (a//2+c//2+a*c) % 2
        assert z == x ^ y ^ (x*y) ^ ((a*b+b*c+a*c) % 2)
        joint[x, y, carry] += ways
        by_size[12-empty][x, y, carry] += ways // comb(12, empty)
    assert list(map(len, buckets)) == [4, 40, 256, 454, 455]
    assert {k: v for k, v in buckets[3].items() if len(v) > 1} == {
        321: [(8, 0, 4, 0), (0, 8, 0, 4)]}
    for b in product(range(2), repeat=3):
        assert absolute[b] == 2**21 + ((sum(b) == 0) - (sum(b) == 3)) * 2**11
    # A basis for all families of supports, by linearity.
    for s, counts in enumerate(by_size):
        assert counts == law([0]*s + [1])
    assert joint == law([comb(12, i) for i in range(13)])
    assert sum(joint.values()) == sum(absolute.values()) == 4**12
    print("distinct suffixes", list(map(len, buckets)))
    print("joint (X, Y, carry)", sorted(joint.items()))


if __name__ == "__main__":
    check_words()
    check_histograms()
    print("prefix involution through seven slots and all 455 histograms passed")

