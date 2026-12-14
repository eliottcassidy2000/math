"""Exact finite illustration of centered prime-sign quarter tests."""

from bisect import bisect_right
from itertools import combinations
from math import isqrt, prod


def primes_up_to(limit):
    bits = bytearray(b"\x01") * (limit + 1)
    bits[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if bits[p]:
            bits[p * p :: p] = bytes((limit - p * p) // p + 1)
    return [i for i, bit in enumerate(bits) if bit]


def sign(p):
    return 1 if p % 4 == 1 else -1


def quarter(b, modulus):
    j = b % (4 * modulus)
    return int(1 <= j <= modulus) - int(2 * modulus < j <= 3 * modulus)


def moduli():
    pool = (3, 7, 11, 19, 23, 31, 43, 47)
    output = []
    for k in range(1, len(pool) + 1):
        for factors in combinations(pool, k):
            modulus = prod(factors)
            if modulus > 100000:
                continue
            # Summing over units modulo 4M gives (1).
            value = 0
            mass = 0
            for b in range(1, modulus + 1, 2):
                if all(b % p for p in factors):
                    for t in (b, b + 2 * modulus):
                        value += sign(t) * quarter(t, modulus)
                        mass += quarter(t, modulus)
            assert value == 2**k and mass == 0
            output.append(modulus)
    return output


def contrast(primes, partial, modulus):
    # Return the exact signed count, the weight sum and the number of
    # nonempty constant pieces of the test (adjacent pieces may merge).
    value = mass = runs = 0
    start = 4 * modulus * (primes[0] // (4 * modulus))
    for offset in range(start, primes[-1] + 1, 2 * modulus):
        first = bisect_right(primes, offset)
        last = bisect_right(primes, offset + modulus)
        if first == last:
            continue
        runs += 1
        factor = 1 if offset % (4 * modulus) == 0 else -1
        value += factor * (partial[last] - partial[first])
        mass += factor * (last - first)
    return value, mass, runs


def certificate(primes, eligible):
    partial = [0]
    for p in primes:
        partial.append(partial[-1] + sign(p))
    best = (0, 0, 0, 0, 0)
    max_period = 32
    for m in eligible:
        value, mass, runs = contrast(primes, partial, m)
        # A length-P template with sign mean a has centered discrepancy
        # <=P/2 on every substring. One sign edit costs at most two.
        n = len(primes)
        numerator = n * (2 * abs(value) - runs * max_period)
        numerator -= abs(mass) * (2 * abs(partial[-1]) + max_period)
        denominator = 4 * (n + abs(mass))
        bound = (numerator + denominator - 1) // denominator
        best = max(best, (bound, m, value, mass, runs))
    seq = [sign(p) for p in primes]
    exact = min(
        sum(min(col.count(1), col.count(-1))
            for col in (seq[i::period] for i in range(period)))
        for period in range(1, max_period + 1)
    )
    assert 0 < best[0] <= exact
    # A constant parity cut at d<=15 would give a sign period <=32.
    gaps = [(v-u)//2 for u,v in zip(primes, primes[1:])]
    for _ in range(16):
        assert {g % 2 for g in gaps} == {0, 1}
        gaps = [abs(v-u) for u,v in zip(gaps, gaps[1:])]
    return (*best, exact)


if __name__ == "__main__":
    primes = primes_up_to(3_000_000)[1:]
    eligible = moduli()
    print("candidate moduli", len(eligible))
    print("odd-prime index, edit bound, M, signed count, mass, pieces, exact minimum")
    for index in range(65536, 196608, 16384):
        block = primes[index:index+16384]
        assert len(block) == 16384
        print(index, *certificate(block, eligible))
