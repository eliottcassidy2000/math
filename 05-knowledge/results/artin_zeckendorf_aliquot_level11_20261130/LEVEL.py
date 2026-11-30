"""Finite checks for the level-11 primitive-root split. Standard library only."""

from fractions import Fraction
from math import isqrt


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def eta_coefficients(limit):
    # f(q)/q = product of (1-q^d)^2 (1-q^(11d))^2.
    coeffs = [1] + [0] * (limit - 1)
    for step in range(1, limit):
        for _ in range(4 if step % 11 == 0 else 2):
            for k in range(limit - 1, step - 1, -1):
                coeffs[k] -= coeffs[k - step]
    return [0] + coeffs


def divisor_sum(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def multiplicative_order(g, p):
    value = 1
    for order in range(1, p):
        value = value * g % p
        if value == 1:
            return order
    raise ValueError("base not invertible modulo this prime")


def check(limit=500):
    coeffs = eta_coefficients(limit)
    for n in range(1, limit + 1):
        m, exponent = n, 0
        while m % 11 == 0:
            m //= 11
            exponent += 1
        assert (coeffs[n] - divisor_sum(m)) % 5 == 0
        assert (divisor_sum(n) - (exponent + 1) * coeffs[n]) % 5 == 0

    examples = {}
    first_tag = {}
    good = 0
    for p in range(5, limit + 1):
        if p == 11 or not prime(p):
            continue
        good += 1
        # At abscissa x count the solutions of (2y+1)^2=1+4(x^3-x^2).
        counts = [0] * p
        for t in range(p):
            counts[t * t % p] += 1
        h = 1 + sum(counts[(1 + 4 * (x**3 - x*x)) % p] for x in range(p))
        assert (p + 1 - h) == coeffs[p] and h % 5 == 0
        if p != 5:
            sign = 1 if pow(5, (p - 1) // 2, p) == 1 else -1
            fibonacci = [0, 1]
            for _ in range(p):
                fibonacci.append((fibonacci[-1] + fibonacci[-2]) % p)
            assert fibonacci[p] == sign % p and fibonacci[p - sign] == 0
        roots = sum((x**3 - 2*x*x + 2) % p == 0 for x in range(p))
        assert (h // 5) % 2 == coeffs[p] % 2 == int(roots == 0)
        assert (pow(-11, (p - 1) // 2, p) == p - 1) == (roots == 1)
        ord2, ord3 = multiplicative_order(2, p), multiplicative_order(3, p)
        if abs(coeffs[p]) in (7, 21):
            first_tag.setdefault(abs(coeffs[p]), (p, ord2, ord3, coeffs[p], h // 5))
        if ord3 == p - 1 and ord2 < p - 1:
            examples.setdefault(h % 2, (p, ord2, ord3, coeffs[p], h // 5))

    for fraction, expected in [(Fraction(1, 110), Fraction(36, 109)),
                               (Fraction(21, 1210), Fraction(1168, 3567))]:
        assert (1 - 2 * fraction) / (3 * (1 - fraction)) == expected
    for local_failure, expected in [(Fraction(1, 20), Fraction(9, 19)),
                                    (Fraction(9, 100), Fraction(41, 91))]:
        assert (Fraction(1, 2) - local_failure) / (1 - local_failure) == expected
    assert examples == {0: (7, 3, 6, -2, 2), 1: (31, 5, 30, 7, 5)}
    assert first_tag == {7: (31, 5, 30, 7, 5), 21: (353, 88, 352, -21, 75)}
    print("First prime tags for absolute coefficients 7 and 21:", first_tag)
    print(f"Ordinary aliquot congruence at all {limit} indices; elliptic tests at {good} good primes >= 5.")
    print("First asymmetric examples (p, ord(2), ord(3), a_p, #E/5):", examples)


if __name__ == "__main__":
    check()
