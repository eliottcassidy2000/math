"""Reproduce the weighted Pascal counts and the ternary Fermat-exponent lift."""
from fractions import Fraction
from functools import reduce
from operator import mul

K = 78557
SELFRIDGE = (3, 5, 7, 13, 19, 37, 73)
OGG = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 47, 59, 71)
POLYGON = (3, 5, 7, 11, 19)


def detector(p):
    if p == 2:
        return 1, None
    powers = [1]
    v = 2 % p
    while v != 1:
        powers.append(v)
        v = 2*v % p
    return len(powers), next((j for j, v in enumerate(powers) if (K*v+1) % p == 0), None)


def hits(n, p):
    return (K * pow(2, n, p) + 1) % p == 0


def coefficients(classes):
    a = b = c = 0
    for r in classes:
        k, low = divmod(r, 4)
        weight = 1 << low.bit_count()
        a += weight
        b += weight * (2 if k % 3 == 0 else -1)
        c += weight * (6 if k == 0 else -3 if k % 3 == 0 else 0)
    return a, b, c


def pascal_residues(bits, modulus):
    v = [1] + [0]*(modulus-1)
    for j in range(bits):
        step = pow(2, j, modulus)
        v = [x + 2*v[(r-step) % modulus] for r, x in enumerate(v)]
    return v


def clock_counts():
    print("detectors (period, residue)", {p: detector(p) for p in sorted(set(OGG+SELFRIDGE))})
    events = {p: {n for n in range(36) if hits(n, p)} for p in SELFRIDGE}
    assert set.union(*events.values()) == set(range(36))
    ogg_misses = {n for n in range(36) if not any(hits(n, p) for p in set(OGG) & set(SELFRIDGE))}
    polygon_misses = {n for n in range(36) if not any(hits(n, p) for p in POLYGON)}
    assert ogg_misses == {3, 27} and polygon_misses == {3, 11, 23, 27, 35}
    assert detector(11) == (10, 6)  # All its hits are already covered by 3.
    for event, classes in list(events.items()) + [("Ogg within seven", ogg_misses),
                                                 ("all polygon misses", polygon_misses)]:
        a, b, c = coefficients(classes)
        for s in range(10):
            counts = pascal_residues(2+6*s, 36)
            assert 9*sum(counts[r] for r in classes) == a*729**s + b*27**s + c*57**s
        print(event, (a, b, c))
    extras = {p: detector(p) for p in set(OGG)-set(SELFRIDGE)}
    extra_odd = {p: (period, residue) for p, (period, residue) in extras.items()
                 if residue is not None and (period % 2 or residue % 2)}
    assert extra_odd == {47: (23, 12), 59: (58, 9), 71: (35, 4)}
    density = Fraction(8, 81) * reduce(mul, (Fraction(m-1, m) for m in (23, 29, 35)))
    assert density == Fraction(23936, 270135)
    print("all Ogg miss cell density:", density)


def ternary_classes():
    for a in range(2, 10):
        q, period = 3**a, 2*3**(a-2)
        def fermat_power(m):
            return pow(2, pow(2, m, 2*3**(a-1)), q)
        residues = {1+fermat_power(m) for m in range(1,period+1)}
        assert {x % q for x in residues} == {x for x in range(q) if (x-2) % 3 == 0 and (x-2) % 9 != 0}
        roots = [m for m in range(1,period+1) if (1+K*fermat_power(m)) % q == 0]
        assert len(roots) == 1
        print("ternary precision, period, positive representative:", a, period, roots[0])


if __name__ == "__main__":
    clock_counts()
    ternary_classes()
