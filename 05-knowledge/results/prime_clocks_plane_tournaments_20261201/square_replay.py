"""Check trace formulas and minimum replacement costs at prime-square clocks."""
from functools import lru_cache
from fractions import Fraction
from math import gcd, isqrt


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def fold(n, modulus):
    residue = n % modulus
    return min(residue, modulus - residue)


def minimum_cover(target, masks):
    masks = tuple(sorted(set(masks) - {0}))

    @lru_cache(maxsize=None)
    def visit(left):
        if not left:
            return 0
        options = min(
            ([m for m in masks if m & (1 << i)] for i in range(left.bit_length()) if left >> i & 1),
            key=len,
        )
        return 1 + min(visit(left & ~m) for m in options)

    return visit(target)


def test(p):
    m = p // 2
    n = p * p
    predicted = {}
    for a in range(1, m + 1):
        for b in range(1, m + 1):
            if gcd(a, b) != 1:
                continue
            r = fold(a * pow(b, -1, n), n)
            assert r not in predicted
            predicted[r] = sum(1 << (b*j - 1) for j in range(1, m // max(a, b) + 1))
    all_marks = (1 << m) - 1
    traces = []
    parent_digits = {g: set() for g in range(2, m + 1)}
    for r in range(1, n // 2 + 1):
        if r % p == 0:
            continue
        actual = sum(1 << (t-1) for t in range(1, m+1) if fold(r*t, n) <= m)
        assert actual == predicted.get(r, 0)
        g = fold(r, p)
        if g > 1 and actual:
            traces.append(actual)
            parent_digits[g].add(r)

    upper_half = all_marks ^ ((1 << (m//2)) - 1)
    prime_covers = [
        sum(1 << (i-1) for i in range(q, m+1, q)) & upper_half
        for q in range(2, m+1) if prime(q)
    ]
    price = 1 + minimum_cover(upper_half, prime_covers)
    assert minimum_cover(all_marks, traces) == price
    qmin = min(len(digits) for digits in parent_digits.values())
    assert len(parent_digits[2]) == 1 + (m + 1) // 2
    assert qmin == len(parent_digits[2])
    if p == 13:
        assert len(parent_digits[5]) == qmin
    if p >= 7:
        assert price >= 3 and qmin >= 3

    # For each second parent, build a minimum-size cover using that parent and
    # all children but 1 of the first. Verify coverage on every primitive time.
    for second, digits in parent_digits.items():
        speeds = [r for r in range(2, n//2+1) if fold(r, p) == 1] + sorted(digits)
        assert len(speeds) == p - 1 + len(digits)
        assert 0 < len(digits) < p
        assert all(any(fold(t*r, n) <= m for r in speeds)
                   for t in range(1, n//2+1) if t % p)
    print(f"p={p} one-missing price={price} smallest one-missing cover={p-1+price} "
          f"least two-parent price={qmin}")


if __name__ == "__main__":
    excess = Fraction(0)
    for n in range(1, 25):
        phi = sum(gcd(n, j) == 1 for j in range(1, n + 1))
        excess += Fraction(phi, n) - Fraction(1, 2)
        assert excess >= Fraction(1, 2)
    for p in range(5, 62):
        if prime(p):
            test(p)
