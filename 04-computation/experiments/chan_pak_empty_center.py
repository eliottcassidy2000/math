"""Exact missing-center certificate. Run with Python and PARI/GP."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod
from subprocess import check_output

from chan_pak_adaptive_gap import chain, concat, covers, profile
from chan_pak_quintic_gaps import TERMINALS, slots
from chan_pak_six_29 import canonical, strong

V = 697476
X = 301309761
H = 207271771
TERMINAL = 809, 17560, 177435
A = (38, 28, 24, 49, 33, 6)
B = (22, 44, 24, 49, 34, 5)


def height(a):
    g, _, p, _, s, _, e = a
    return g+p-s-e


def divisors(factors):
    """All divisors of the product, with elementary primality checks."""
    assert all(p >= 2 and all(p % k for k in range(2, isqrt(p)+1)) for p in factors)
    return [prod(p**e for p, e in zip(factors, exponents))
            for exponents in product(*(range(n+1) for n in factors.values()))]


def slot_filter():
    u, v, w = 809*(2*X-H), 17560*(H+60+X), 177435*X
    factors = [{809: 1, 395347751: 1}, {2: 6, 5: 1, 439: 1, 63572699: 1},
               {3: 3, 5: 1, 3943: 1, 100436587: 1}]
    lists = list(map(divisors, factors))
    assert tuple(map(max, lists)) == (u, v, w)
    candidates = []
    for a, b, c in product(*lists):
        if (a, b, c) != (1, 1, 1):
            if b < 2*a or c < 3*b-3*a or c % 3:
                continue
            if b % 4 and (a, b, c) != (1, 2, 3):
                continue
            if not any((b-(-1)**j*a) % 3 == 0 and (c-3**j*a) % 8 == 0
                       for j in (0, 1)):
                continue
        x = w//c
        h = 2*x-u//a
        z = v//b-h-x
        if 1 <= h <= x+z and h % 2 and 1 <= z <= 2*x:
            candidates.append((a, b, c, x, h, z))
    print("Slot triples tested", prod(map(len, lists)), "survivors", candidates)
    assert candidates == [(*TERMINAL, X, H, 60)]
    b1, b2, b3 = covers()
    assert gcd(b1, b2) == 234610489
    assert 2*b1*w < b2 and 5*b2*w < 2*b3
    assert covers(1) == (7*b1, 7*b2, 7*b3)
    p = -b1*u+b2*v+2*b3*w
    assert p % gcd(b1, b2) and p % 7 and check_output(
        ["gp", "-fq", "-s", "128M"], input=f"print(isprime({p}))\n", text=True
    ).strip() == "1"
    print("Prime", p)
    return p


def small_count(rows):
    """Path count capped above the budget, by successive choices of first vertex."""
    @lru_cache(None)
    def walk(rest, eligible):
        if not rest:
            return 1
        total = 0
        while eligible:
            bit = eligible & -eligible
            eligible -= bit
            left = rest ^ bit
            total += walk(left, left & rows[bit.bit_length()-1])
            if total > 60:
                return 61
        return total

    full = (1 << len(rows))-1
    ans = walk(full, full)
    walk.cache_clear()
    return ans


def components():
    """Each strong tournament of order n>3 extends a strong (n-1)-tournament."""
    yield (0,), 1
    small = {(2, 4, 1)}
    amounts = []
    for n in range(3, 10):
        amounts.append(len(small))
        for rows in small:
            yield rows, small_count(rows)
        if not small:
            break
        bigger = set()
        for rows in small:
            for m in range(1, (1 << n)-1):
                extended = tuple(r | ((m >> i & 1) << n) for i, r in enumerate(rows))
                extended += (((1 << n)-1-m),)
                if small_count(extended) <= 60:
                    bigger.add(canonical(extended))
        small = bigger
    assert amounts == [1, 1, 6, 35, 66, 23, 0]
    print("Strong types at path count <=60, orders 3 through 9", amounts)


def possible_endings():
    # P and S are additive in the set of marked vertices.
    endings = set()
    values = Counter()
    prefix_ends = []
    for rows, g in components():
        if g in (3, 15):
            prefix_ends.append((rows, g))
        if g < 2 and len(rows) != 1:
            raise AssertionError(rows)
        if not any(60 % k == 0 and (60//k) % 2 for k in range(g, 2*g+1)):
            continue
        bits = [profile(rows, 1 << i) for i in range(len(rows))]
        f = bits[0][1]
        assert all(pair[:2] == (g, f) for pair in bits)
        for mask in range(1 << len(rows)):
            active = [b for i, b in enumerate(bits) if mask >> i & 1]
            s = sum(b[4] for b in active)
            z, rem = divmod(60, g+s)
            if rem or z % 2 == 0:
                continue
            p = sum(b[2] for b in active)
            if (X-z*p) % f:
                continue
            key = (g, f, p, s, z)
            endings.add(key)
            values[key, profile(rows, mask)] += 1
    print("Ending types", sorted(endings))
    assert endings == {(3, 12, 3, 1, 15), (45, 432, 129, 15, 1)}
    tail = {pr for (k, pr) in values if k[0] == 45}
    assert tail == {(45, 432, 129, 258, 15, 30, e) for e in (20, 22, 24, 28, 30)}
    assert {pr[3] for k, pr in values if k[0] == 3} == {6}
    assert (X-45) % 12 == 0
    y = (X-45)//12
    assert H % 3 and y % 3 == 1
    # If y comes from a product-15 word ending in a tile of product
    # divisible by 3, the prefix product is 5 or 1.
    for rows, g in prefix_ends:
        f = profile(rows, 0)[1]
        assert all((y-(15//g)*profile(rows, m)[2]) % f
                   for m in range(1 << len(rows)))
    return tail


def main():
    p = slot_filter()
    assert slots(tuple(TERMINALS[0])) == TERMINAL
    assert slots(tuple(TERMINALS[1])) == (809, 17560, 177675)
    valid = possible_endings()
    left = chain(V, V.bit_length())
    assert left == (1, 1048576, V, 912810, 0, 0, 90302)
    assert X == 432*V+129
    heights = sorted(height(concat([left, d])) for d in valid)
    assert heights == [H+i for i in (-4, -2, 2, 4, 6)]
    assert V & (V << 1) == 0 and V % 2 == 0
    b1, b2, b3 = covers()
    changed = {(i, j) for i in range(6) for j in range(6)
               if A[i] >> j & 1 and not B[i] >> j & 1}
    assert changed == {(0, 5), (5, 1), (1, 4), (4, 0)}
    coefficient = 809*b1+17560*b2
    for board, shift in [(A, -2), (B, 2)]:
        assert strong(board)
        right = profile(board, 34)
        assert right in valid and right[6] == 26-shift
        assert 34 & (34 << 1) == 0
        h = height(concat([left, right]))
        assert h == H+shift
        actual = coefficient*h+17560*b2*60+(-2*809*b1+17560*b2+2*177435*b3)*X
        assert actual == p+shift*coefficient
    print("Heights at the surviving triple", heights)


if __name__ == "__main__":
    main()
