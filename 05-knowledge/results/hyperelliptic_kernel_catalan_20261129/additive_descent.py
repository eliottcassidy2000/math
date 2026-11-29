"""Finite local obstructions used in the rational Jacobian rank computation."""
from fractions import Fraction
from itertools import permutations
from math import gcd


def local_obstruction(a, b, d, modulus):
    """Does d*u^4 + a*u^2*v^2 + (b/d)*v^4 miss squares for every primitive pair?"""
    squares = {x * x % modulus for x in range(modulus)}
    for u in range(modulus):
        for v in range(modulus):
            if gcd(gcd(u, v), modulus) != 1:
                continue
            value = d*u**4 + a*u*u*v*v + (b//d)*v**4
            if value % modulus in squares:
                return False
    return True


def point_count(a, b, p):
    return 1 + sum((y*y-x*(x*x+a*x+b)) % p == 0
                   for x in range(p) for y in range(p))


def main():
    determinants = {abs(a*d-b*c) for a,b,c,d in permutations((2,3,5,7))}
    assert determinants == {1, 11, 29}
    checks = [
        (-28, 100, {2:16, 5:32, 10:16}),
        (-4, 484, {2:64, 11:16, 22:16}),
        (0, -900, {10:25}),
        (0, 3600, {2:16, 3:9, 5:27, 6:16, 10:16, 15:9, 30:16}),
    ]
    for a,b,tests in checks:
        for d,modulus in tests.items():
            assert b % d == 0 and local_obstruction(a,b,d,modulus)
        print((a,b), 'excluded square classes and moduli', tests)
    for a,b,points in [
        (14,24,[(8,40),(0,0),(-2,0),(-12,0)]),
        (2,-120,[(-12,0),(10,0),(-1,11),(-8,24)]),
        (0,-900,[(30,0),(-30,0),(45,225)]),
    ]:
        assert all(y*y == x*(x*x+a*x+b) for x,y in points)
    assert [point_count(14,24,p) for p in (7,11)] == [8,12]
    assert [point_count(0,-1,p) for p in (3,5)] == [4,8]
    x,y,a,b = 8,40,14,24
    slope = Fraction(3*x*x+2*a*x+b,2*y)
    twice_x = slope**2-a-2*x
    assert (slope,twice_x,slope*(x-twice_x)-y) == (Fraction(11,2),Fraction(1,4),Fraction(21,8))
    print('ranks of the additive elliptic curve and the three genus-two Jacobians:', 1, (1,2,3))


if __name__ == '__main__':
    main()
