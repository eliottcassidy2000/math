"""Exact arithmetic for MOORE-POLE-TREE.md. Uses only the standard library."""
from collections import Counter
from fractions import Fraction
from math import gcd


def folded_orbits(n):
    def fold(x):
        x %= n
        return min(x, (-x) % n)

    assert gcd(n, 3) == 1
    remaining = set(range(1, n // 2 + 1))
    result = []
    while remaining:
        start = min(remaining)
        x = start
        cycle = []
        while x in remaining:
            remaining.remove(x)
            cycle.append(x)
            x = fold(3 * x)
        assert x == start
        result.append(cycle)
    return result


def add(*parts):
    result = Counter()
    for term in parts:
        result.update(term)
    return result


def multiply(a, b):
    out = Counter()
    for x, cx in a.items():
        for y, cy in b.items():
            out[(x + y) % 133] += cx * cy
    return out


def reduce_cyclotomic(a):
    # Phi_133 = (1 + X^19 + ... + X^114)/(1 + X + ... + X^6).
    numerator = [int(i % 19 == 0) for i in range(115)]
    modulus = [0] * 109
    for i in reversed(range(109)):
        modulus[i] = numerator[i + 6]
        for j in range(7):
            numerator[i + j] -= modulus[i]
    assert not any(numerator) and modulus[-1] == 1
    coefficients = [a[i] for i in range(133)]
    for i in reversed(range(108, 133)):
        lead = coefficients[i]
        for j, coeff in enumerate(modulus):
            coefficients[i - 108 + j] -= lead * coeff
    assert not any(coefficients[108:])
    return coefficients[:108]


def trace(p, index):
    exponent = (133 // p) * pow(3, index, p)
    return Counter([exponent % 133, -exponent % 133])


def check_fields():
    a = [add(*(trace(19, j + 3 * r) for r in range(3))) for j in range(3)]
    b = [trace(7, j) for j in range(3)]
    for roots, values in [(a, (-1, -6, 7)), (b, (-1, -2, 1))]:
        expressions = [add(*roots), add(*(multiply(roots[j - 1], roots[j])
                                          for j in range(3))),
                       multiply(multiply(roots[0], roots[1]), roots[2])]
        for expr, value in zip(expressions, values):
            assert reduce_cyclotomic(expr) == [value] + [0] * 107
    for sign, norm in [(1, 69), (-1, -64)]:
        conjugates = [add(*(multiply(a[j], b[(sign * j + k) % 3])
                            for j in range(3))) for k in range(3)]
        e1 = add(*conjugates)
        e2 = add(*(multiply(conjugates[j - 1], conjugates[j]) for j in range(3)))
        e3 = multiply(multiply(conjugates[0], conjugates[1]), conjugates[2])
        for expr, value in zip([e1, e2, e3], [1, -44, norm]):
            assert reduce_cyclotomic(expr) == [value] + [0] * 107
        print(f'cyclotomic elementary symmetric functions: 1, -44, {norm}')


def main():
    spherical = []
    for r, s in [(3, 3), (3, 4), (4, 3), (3, 5), (5, 3)]:
        excess = Fraction(1, r) + Fraction(1, s) - Fraction(1, 2)
        flags = 4 / excess
        vertices = flags / (2 * s)
        assert vertices.denominator == 1
        spherical.append(int(vertices) - 1)
    assert spherical == [3, 5, 7, 11, 19]
    assert abs(3 * -3 - 3 * 3) == 18
    for n, lengths in [(5, [2]), (7, [3]), (11, [5]), (19, [9]),
                       (35, [2, 3, 12]), (67, [11, 11, 11]), (131, [65])]:
        observed = sorted(map(len, folded_orbits(n)))
        assert observed == lengths
        print(f'{n}: folded tripling periods {observed}')
    check_fields()


if __name__ == '__main__':
    main()
