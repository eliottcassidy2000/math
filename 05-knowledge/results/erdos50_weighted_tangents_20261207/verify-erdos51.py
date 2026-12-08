#!/usr/bin/env python3
"""Check the exact depth-seven Erdős #51 seed; only stdlib integers."""
from math import isqrt, prod

Q = 112847022209165612843
P = 225694044418331225687
FACTORS = (3, 5, 17, 257, 65537, 641, 274177)
CERTIFICATES = {
    P: ((2, Q), 5),
    Q: ((2, 19, 109, 151, 2323259, 77661439), 2),
    109: ((2, 2, 3, 3, 3), 6),
    151: ((2, 3, 5, 5), 6),
    2323259: ((2, 7, 165947), 2),
    77661439: ((2, 3, 12943573), 13),
    165947: ((2, 11, 19, 397), 2),
    12943573: ((2, 2, 3, 23, 23, 2039), 2),
    397: ((2, 2, 3, 3, 11), 5),
    2039: ((2, 1019), 7),
    1019: ((2, 509), 2),
    509: ((2, 2, 127), 2),
    127: ((2, 3, 3, 7), 3),
}


def prove_prime(n):
    """Lucas: a unit of order n-1 forces n to be prime."""
    if n not in CERTIFICATES:
        assert n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))
        return
    factors, g = CERTIFICATES[n]
    assert prod(factors) == n - 1
    for p in set(factors):
        prove_prime(p)
        assert pow(g, (n - 1) // p, n) != 1
    assert pow(g, n - 1, n) == 1


def main():
    prove_prime(P)
    assert P == 2 * Q + 1
    M = prod(FACTORS)
    assert M == 754829579994418815
    assert Q == (M + 1) // 2 + 149 * M
    assert 1 < ((Q - 1) // 2) and (Q - 1) & (Q - 2)
    for j, f in enumerate(FACTORS):
        prove_prime(f)
        assert 1 < f < P and pow(2, 2**j, f) == f - 1
        assert (2 * Q - 1) % f == 0
    for b in range(128):
        assert any((1 + Q * pow(2, b, f)) % f == 0 for f in FACTORS) == (b != 1)
    assert all(1 < FACTORS[j] < 2**(2**j) + 1 for j in (5, 6))
    allowed_odd = {(1 + weight) % 128 for weight in range(32)}
    assert len(set(range(128)) - allowed_odd) == 96
    print("Lucas certificates and all 128 exponent residues verified.")


if __name__ == "__main__":
    main()
