"""Petersen blocks from norm-one five-term relations on binary field circles."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb


def hecke_blocks(m):
    """Schoof–van der Vlugt Thm. 5.2 and Prop. 6.1, specialized to even m."""
    assert m >= 2 and m % 2 == 0
    q = 2**m
    previous, current = 2, 4
    for _ in range(2, m + 1):
        previous, current = current, 4 * current - 64 * previous
    trace = {1: 0, 3: q*q, 5: current}
    coeff = {(0, 0): 1, (1, 1): 1}
    for i in range(1, 5):
        for j in range((i + 1) % 2, i + 2, 2):
            coeff[i + 1, j] = Fraction(
                q * coeff.get((i, j + 1), 0) + coeff.get((i, j - 1), 0)
                - (q + 2 - i) * coeff.get((i - 1, j), 0), i + 1
            )
    correction = sum(coeff[5, j] * (1 + trace[j]) for j in trace)
    count = (comb(q + 1, 5) - (q + 1) * correction) / (q*q)
    assert count.denominator == 1
    return int(count)


def multiply(x, y, modulus):
    result = 0
    leading = 1 << (modulus.bit_length() - 1)
    while y:
        if y & 1:
            result ^= x
        y >>= 1
        x <<= 1
        if x & leading:
            x ^= modulus
    return result


def power(x, n, modulus):
    result = 1
    while n:
        if n & 1:
            result = multiply(result, x, modulus)
        x = multiply(x, x, modulus)
        n >>= 1
    return result


def direct(m, modulus):
    q = 2**m
    units = set()
    for x in range(1, q*q):
        units.add(power(x, q-1, modulus))
        if len(units) == q+1:
            break
    assert len(units) == q+1
    assert all(power(u, q+1, modulus) == 1 for u in units)
    pairs = {a ^ b: (a, b) for a, b in combinations(units, 2)}
    assert len(pairs) == comb(q+1, 2) and pairs.keys().isdisjoint(units)
    blocks = {frozenset((1, *pair, *pairs[s ^ 1]))
              for s, pair in pairs.items() if s ^ 1 in pairs}
    assert all(len(block) == 5 for block in blocks)
    total = (q+1) * len(blocks) // 5
    through_pair = Counter(a for block in blocks for a in block if a != 1)
    degrees = Counter(through_pair[a] for a in units if a != 1)
    if m == 4:
        for a in units - {1}:
            tr, v = 0, a
            for _ in range(2*m):
                tr ^= v
                v = multiply(v, v, modulus)
            assert through_pair[a] == 3-tr
    return total, dict(sorted(degrees.items()))


if __name__ == '__main__':
    for m, modulus in [(2, 0x13), (4, 0x11b), (8, 0x1100b)]:
        count, degrees = direct(m, modulus)
        assert count == hecke_blocks(m)
        print(f'q={2**m} blocks={count} ratios by multiplicity={degrees}')
    for m in (16, 32):
        print(f'q={2**m} blocks by Hecke formula={hecke_blocks(m)}')
