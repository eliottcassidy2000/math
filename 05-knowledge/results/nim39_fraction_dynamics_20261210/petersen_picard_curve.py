"""Symbolic curve and map identities, plus inertia from the five-letter action."""
from itertools import combinations

from sympy import I, Rational, expand, rem, simplify, sqrt, symbols

s, y = symbols("s y")
quartic = 9*s**4 + 33*s**2 + 64
equation = y**3 - quartic
t = -Rational(3, 2)*(s**2+1)
u, v = -t*y/6, s*(t**2-2*t+6)/6
j = -t**3*(2*t**2-5*t+20)/108
x, z = 4*y, 4*(6*s**2+11)


def on_curve(expr):
    return expand(rem(expand(expr), equation, y)) == 0


def check_maps():
    assert on_curve(u**3-j) and on_curve(v**2-j+1)
    assert on_curve(x**3-z**2-2160)
    assert u.subs(s, -s) == u and v.subs(s, -s) == -v
    assert len({simplify((a*sqrt(15) + b*9*I)/6)
                for a in (1,-1) for b in (1,-1)}) == 4
    for sign in (1, -1):
        r = (5 + sign*3*sqrt(-15))/4
        point = -sign*12*sqrt(-15)
        assert simplify(2*r*r-5*r+20) == 0
        assert simplify(point**2+2160) == 0
        assert simplify(z-point+16*(t-r)) == 0
        for imag in (1, -1):
            root = (sqrt(15) + imag*9*I)/6
            assert simplify(quartic.subs(s, sign*root)) == 0
    print("Two rational elliptic maps and both pullback flex divisors verified.")


def check_inertia():
    letters = range(5)
    duads = list(map(frozenset, combinations(letters, 2)))
    cards = {frozenset((a, b)) for a, b in combinations(duads, 2) if not a & b}
    lengths = []
    while cards:
        current = next(iter(cards))
        size = 0
        while current in cards:
            cards.remove(current)
            size += 1
            current = frozenset(frozenset((v+1) % 5 for v in pair) for pair in current)
        lengths.append(size)
    assert lengths == [5, 5, 5]
    assert 1 + sum(n-1 for n in lengths)//2 == 7
    assert 1 + (5-1)//2 == 3
    print("Torus cusp cycle lengths:", lengths, "intermediate genera: 3 and 7")


if __name__ == "__main__":
    check_maps()
    check_inertia()
