"""Exact finite arithmetic used in PRIMES.md. Run with standard Python 3."""

from fractions import Fraction
from math import isqrt


def fibonacci_mod(n, p):
    x, y = 0, 1
    for bit in bin(n)[2:]:
        a = x * (2 * y - x) % p
        b = (x * x + y * y) % p
        x, y = (a, b) if bit == "0" else (b, (a + b) % p)
    return x


def primes_in_progression(bound):
    return [
        p for p in range(11, bound + 1, 5)
        if all(p % d for d in range(2, isqrt(p) + 1))
    ]


def race_crossings(bound):
    """Products compare exp(A) with 1 using integers, including exact ties."""
    numerator = denominator = 1
    previous_sign = 0
    crossings = []
    for p in primes_in_progression(bound):
        if fibonacci_mod((p - 1) // 5, p) == 0:
            numerator *= p**4
        else:
            denominator *= p
        sign = (numerator > denominator) - (numerator < denominator)
        if sign != previous_sign:
            crossings.append((p, sign))
            previous_sign = sign
    return crossings


if __name__ == "__main__":
    small = primes_in_progression(99)
    assert small == [11, 31, 41, 61, 71]
    assert fibonacci_mod(2, 11) == 1
    small_mass = sum(Fraction(1, 2 ** (isqrt(p) - 1)) for p in small)
    # Write m=10+j. The dyadic moments sum j^k/2^j for k=0,1,2 to 2,2,6.
    tail = Fraction(2 * 6 + 47 * 2 + 275 * 2, 5 * 2**9)
    margin = 1 - small_mass - tail
    assert (small_mass, tail, margin) == (
        Fraction(47, 128), Fraction(41, 160), Fraction(241, 640)
    )
    crossings = race_crossings(1000)
    assert crossings == [
        (11, -1), (461, 1), (641, -1), (691, 1),
        (761, -1), (881, 1), (941, -1), (991, 1)
    ]
    print(f"small mass <= {small_mass}, tail <= {tail}, margin >= {margin}")
    print(f"all strict sign changes from the initial tie through 1000: {crossings}")
