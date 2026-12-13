"""Exact degree-ten quotient identity and finite residual twist sieve."""

from collections import Counter
from itertools import product
from sympy import Rational, cancel, diff, factor, symbols


def map_identity():
    t = symbols('t')
    f = 9*t*t + 33*t + 64
    R = 3*(3*t*t-1664*t+12288)/(t*(3*t+64)**2)
    D = Rational(2, 3)*diff(f, t)*R + f*diff(R, t)
    assert cancel(9*t*D**2 - f**2*R**3) == 337500
    assert f.subs(t, 0) == 64 and f.subs(t, -Rational(64, 3)) == 3456
    assert factor(R).as_numer_denom()[0].subs(t, -Rational(64, 3)) != 0
    print('Degree-ten pullback yields constant 337500.')
    def value(expr, u):
        num, den = cancel(expr).as_numer_denom()
        return int(num.subs(t, u))*pow(int(den.subs(t, u)), -1, 19) % 19

    fibers = Counter({None: 1})
    for s in range(19):
        u = s*s % 19
        for y in range(19):
            if (y**3-f.subs(t, u)) % 19:
                continue
            point = None if u*(3*u+64) % 19 == 0 else (
                y*y*value(R, u) % 19, 3*s*value(D, u) % 19)
            fibers[point] += 1
    assert fibers.pop(None) == 4
    assert fibers == {(x, y): 3 for x in (2, 3, 14) for y in (7, 12)}
    singer = {0, 1, 3, 9}
    differences = Counter((a-b) % 13 for a in singer for b in singer if a != b)
    assert differences == {v: 1 for v in range(1, 13)}
    assert all({(a+h) % 13 for a in singer} != {-a % 13 for a in singer} for h in range(13))
    print('At 19 the rational image is the union of opposite Singer difference sets.')



def sieve():
    twists = {sign*2**a*3**b*5**c
              for sign, a, b, c in product((-1, 1), range(6), range(6), range(6))}
    for p in (7, 13, 19, 31):
        cubes = [0]*p
        for y in range(p):
            cubes[y**3 % p] += 1
        chi = [0]+[1 if pow(x, (p-1)//2, p) == 1 else -1 for x in range(1, p)]

        def trace(b):
            return -sum(chi[(x**3+b) % p] for x in range(p))

        t_curve = p-sum(cubes[(9*x**4+33*x*x+64) % p] for x in range(p))
        remainder = t_curve - trace(-2160) - trace(-1)
        twists = {b for b in twists if trace(b) == remainder}
        print(f'p={p}: residual trace {remainder}; {len(twists)} candidates')
    assert twists == {-12500, 337500}


if __name__ == '__main__':
    map_identity()
    sieve()
