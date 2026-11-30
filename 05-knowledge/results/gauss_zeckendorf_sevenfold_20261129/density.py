#!/usr/bin/env python3
"""Exact checks for DENSITY.md. Uses only the Python standard library."""

from fractions import Fraction
from math import isqrt


PREFIX = 4_294_969_295
RIBBON_PRIME = 80_249_644_331
FRONTIER_PRIMES = (34_359_738_421, 34_359_739_333, 4_908_534_053)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def lower_twice_atanh(z, terms=12):
    """Positive truncation of log((1+z)/(1-z)), valid for 0<z<1."""
    return 2 * sum(z ** (2*j + 1) / (2*j + 1) for j in range(terms))


def tail_bound(x, lower_log):
    return (1 + 1 / (2 * lower_log)) / (x * lower_log)


def upper_decimal(x, places):
    scale = 10 ** places
    ceiling = -((-x.numerator * scale) // x.denominator)
    return f"{ceiling // scale}.{ceiling % scale:0{places}d}"


def generated_support(generators, limit):
    reachable = bytearray(limit + 1)
    reachable[1] = 1
    for g in sorted(generators):
        for n in range(g, limit + 1, g):
            if reachable[n // g]:
                reachable[n] = 1
    return reachable


def classified_support(bank_primes, sevenfold_primes, limit):
    # For 7-free m, record separately whether m meets the single-seven test.
    smooth = generated_support(bank_primes, limit)
    repairable = bytearray(limit + 1)
    for factor in {9} | sevenfold_primes:
        for m in range(factor, limit + 1, factor):
            repairable[m] = 1
    classified = bytearray(limit + 1)
    for n in range(1, limit + 1, 2):
        m = n
        e = 0
        while m % 7 == 0:
            m //= 7
            e += 1
        classified[n] = smooth[m] and (e != 1 or repairable[m])
    return classified


def check_small_bank():
    b, r, limit = 343, 347, 150_000
    prefix = set(range(3, b + 1, 2)) - {7, 21}
    p = {v for v in prefix if is_prime(v)}
    q = {v for v in p if v != 3 and 7*v <= b}
    for extras, new_p, new_q in [(set(), set(), set()),
                                  ({r}, {r}, set()),
                                  ({r, 7*r}, {r}, {r})]:
        actual = generated_support(prefix | extras, limit)
        expected = classified_support(p | new_p, q | new_q, limit)
        require(actual == expected, f"support mismatch for generators {extras}")
    require(actual[7*r] and actual[49*r] and actual[r*r], "pair controls")
    require(not actual[7] and not actual[21] and not actual[7*53],
            "single-seven exclusions")
    require(actual[63*53] and actual[7*5*53], "repairing primes")
    require((7*r)**2 == 49*r**2, "overlap of sevenfold squares")
    return limit


def main():
    require(PREFIX == 2**32 - 1 + 2000, "lower prefix endpoint")
    primes = (RIBBON_PRIME,) + FRONTIER_PRIMES
    require(len(set(primes)) == 4 and all(p > PREFIX and is_prime(p) for p in primes),
            "fresh valuations require four distinct primes above the prefix")
    require(7*FRONTIER_PRIMES[2] == 34_359_738_371, "frontier sevenfold")
    require(7*RIBBON_PRIME == 561_747_510_317, "ribbon sevenfold")

    log_two = lower_twice_atanh(Fraction(1, 3))
    log_eight_sevenths = lower_twice_atanh(Fraction(1, 15))
    # B > 2^32 and B/7 > 2^29 * (8/7).
    bound = Fraction(3, 4) * (tail_bound(PREFIX, 32*log_two)
              + tail_bound(Fraction(PREFIX, 7), 29*log_two + log_eight_sevenths) / 49)
    require(bound < Fraction(9314, 10**15), "rounded deficit upper bound")
    high = 34_359_740_367
    high_bound = Fraction(3, 4) * (tail_bound(high, 35*log_two)
                  + tail_bound(Fraction(high, 7), 32*log_two + log_eight_sevenths) / 49)
    require(high_bound < Fraction(1062, 10**15), "higher-prefix conditional bound")
    pair_floor = Fraction(5, 441 * (RIBBON_PRIME**2 - 1))
    require(pair_floor > Fraction(176, 10**26), "pair-specific density increase")
    limit = check_small_bank()
    print(f"Upper bound for normalized deficit: {upper_decimal(bound, 15)} (rounded up)")
    print("Paired ribbon density gain over its prime alone: > 1.76e-24")
    print(f"Three generator banks agree on every height through {limit}")
    print("Four fresh prime valuations verified by trial division")


if __name__ == "__main__":
    main()
