"""Necessary digit-histogram test for prime-square p+1 clock covers. No dependencies."""

from itertools import combinations_with_replacement
from math import isqrt


def require(condition, message):
    if not condition:
        raise ValueError(message)


def primes(limit):
    return [k for k in range(5, limit + 1)
            if all(k % d for d in range(2, isqrt(k) + 1))]


def cyclic_product(a, b, p):
    """Pack coefficients in a carry-free radix, then reduce x^p=1 and mod p²."""
    modulus = p * p
    stride = ((p * (modulus - 1)**2).bit_length() + 7) // 8

    def pack(poly):
        return int.from_bytes(b''.join(c.to_bytes(stride, 'little') for c in poly), 'little')

    data = (pack(a) * pack(b)).to_bytes(2*p*stride, 'little')
    coeffs = [int.from_bytes(data[i:i+stride], 'little') for i in range(0, len(data), stride)]
    return [(coeffs[i] + coeffs[i+p]) % modulus for i in range(p)]


def inverse_histogram(f, p):
    exponent = p*p - 1
    delta = [1] + [0]*(p-1)
    inverse, power = delta, f
    while exponent:
        if exponent & 1:
            inverse = cyclic_product(inverse, power, p)
        exponent //= 2
        if exponent:
            power = cyclic_product(power, power, p)
    scale = pow(sum(f), -p, p*p)
    inverse = [(scale*v) % (p*p) for v in inverse]
    require(cyclic_product(inverse, f, p) == delta, "Histogram inverse")
    return inverse


def clock_data(p):
    m = (p-1)//2
    q = [(pow(k, p-1, p*p)-1)//p for k in range(1, m+1)]
    f = [0]*p
    for a in q:
        f[a] += 1
    require(1 in f, "No singleton digit fiber to certify full parent-chart recovery")
    inv = inverse_histogram(f, p)
    phase = [[q[min(k*y % p, -k*y % p)-1] for y in range(1, m+1)]
             for k in range(1, m+1)]
    return phase, inv


def survives(inverse, extra, p):
    # A constant digit shift rotates the forced histogram, preserving rejection.
    for z in range(p):
        value = (1 + sum(inverse[(z-e) % p] for e in extra)) % (p*p)
        if value > p+1:
            return False
    return True


def classes(p, one_deficit):
    phase, inverse = clock_data(p)
    m = (p-1)//2
    normalized, accepted = [0, 0], [0, 0]
    # All parents have two children, with two extra increments. Normalize one to parent 1.
    for b in range(m):
        normalized[0] += 1
        extra = [(u+v) % p for u,v in zip(phase[0], phase[b])]
        accepted[0] += survives(inverse, extra, p)
    # One normalized singleton parent. Distribute three extra increments over the rest.
    if one_deficit:
        for i, j, k in combinations_with_replacement(range(1, m), 3):
            normalized[1] += 1
            extra = [(a+b+c-u) % p for a,b,c,u in
                     zip(phase[i], phase[j], phase[k], phase[0])]
            accepted[1] += survives(inverse, extra, p)
    return normalized, accepted


def main():
    p = 5
    actual = (1, 3, 4, 6, 7, 8)
    require(all(any(min((x*t) % 25, (-x*t) % 25) <= 2 for x in actual)
                for t in range(1, 25) if t % p), "Actual six-speed control at 5")
    totals = [0, 0]
    counts = [0, 0]
    for p in primes(997):
        one_deficit = p <= 113
        attempts, found = classes(p, one_deficit)
        if p in (5,7,11,13):
            expected = {5: [2,1], 7: [1,2], 11: [0,0], 13: [6,20]}
            require(found == expected[p], "Hostile small-prime controls")
            print(f"p={p}: normalized presentations passing the histogram test {found}")
            continue
        require(found == [0,0], f"Unexpected histogram survivor at {p}")
        for j in range(2):
            totals[j] += attempts[j]
        counts[0] += 1
        counts[1] += one_deficit
    print("Every tested prime from 5 through 997 had a singleton Fermat-quotient fiber.")
    print(f"Deficit 0, 17 ≤ p ≤ 997: {counts[0]} primes, {totals[0]} presentations, 0 survivors.")
    print(f"Deficit 1, 17 ≤ p ≤ 113: {counts[1]} primes, {totals[1]} presentations, 0 survivors.")


if __name__ == '__main__':
    main()
