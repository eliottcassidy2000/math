"""Finite checks for the critical-rank trace quotients."""

from fractions import Fraction
from math import comb


def multiply(x, y, modulus):
    top = 1 << (modulus.bit_length() - 1)
    result = 0
    while y:
        if y & 1:
            result ^= x
        x <<= 1
        if x & top:
            x ^= modulus
        y >>= 1
    return result


def power(x, exponent, modulus):
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, x, modulus)
        x = multiply(x, x, modulus)
        exponent >>= 1
    return result


def trace(x, modulus):
    total = 0
    for _ in range(modulus.bit_length() - 1):
        total ^= x
        x = multiply(x, x, modulus)
    assert total in (0, 1)
    return total


def check(modulus, directions):
    size = 1 << (modulus.bit_length() - 1)
    # Every nonzero polynomial class has an inverse for the given modulus.
    assert all(power(x, size-1, modulus) == 1 for x in range(1, size))
    targets = {1}
    for delta in directions:
        targets |= {x ^ delta for x in targets}
    assert len(targets) == 2**len(directions) and 0 not in targets
    assert all(trace(power(x, size-2, modulus), modulus) == 0 for x in targets)
    print(f"q={size}: forbidden affine trace fiber of size {len(targets)}")


if __name__ == "__main__":
    check(0x13, [6, 10])
    check(0x11b, [2, 13, 81, 177])
    m = 2**16
    q = m*m
    n = q+1
    k = 1 + Fraction(n, m-1) + Fraction(comb(n, 2), (m-1)**2)
    failure = m / (k * (1-Fraction(m-1, q*q)))
    assert failure < Fraction(1, 2**15)
    print(f"at q=2^32, rank-16 all-target failure probability <= {float(failure):.12g}")
