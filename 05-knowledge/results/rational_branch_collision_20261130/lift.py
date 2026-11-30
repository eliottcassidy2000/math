"""Check the normalized local lift of the explicit Kummer pencil in level.py."""
from itertools import product

import sympy as sp


def main():
    t = sp.symbols('t')
    w, s = t**4 + 1, t**2
    b = w**2 - 36*s**2
    seed = w*b
    u, v = w + 6*sp.I*s, w - 6*sp.I*s
    q = -2*sp.I*w*s
    assert (u**2 - b + 6*q).expand() == 0
    assert (v**2 - b - 6*q).expand() == 0
    assert (b*q*(b**2-36*q**2) + 2*sp.I*seed*s*(u*v)**2).expand() == 0

    def mod5(f):
        return sp.Poly(f, t, modulus=5)

    # At the collision t=0 the two pole factors multiply to
    # t^2 + 5*h*t mod 25. The remaining even pole at infinity has a
    # linear square root of the form 1 + 5*j*t, up to scalar. These
    # give every possible first-order denominator compatible with both.
    index = (1, 2, 3)
    constraints = []
    for sign, root in [(-1, w + 2*s), (1, w - 2*s)]:
        residue = (b + sign*6*w*s - root**2).expand()/5
        root = mod5(root)
        residue = mod5(residue).rem(root)
        columns = [mod5(sign*6*w*t**j).rem(root) for j in index]
        constraints.append((residue, columns))
    surviving = []
    for guesses in product(range(5), repeat=3):
        if all((r + sum(a*c for a, c in zip(guesses, cols))).is_zero
               for r, cols in constraints):
            surviving.append(guesses)
    assert surviving == [(0, 2, 0)], surviving
    modulus, i = 5, 2
    for _ in range(12):
        modulus *= 5
        (i,) = (j for j in range(i, modulus, modulus//5) if (j*j + 1) % modulus == 0)
        scalar = -2*i % modulus
        if modulus == 25:
            assert scalar == 11
        assert sp.Poly((w + 6*i*s)**2 - b + 6*scalar*w*s, t, modulus=modulus).is_zero
        assert sp.Poly((w - 6*i*s)**2 - b - 6*scalar*w*s, t, modulus=modulus).is_zero
    charts = [(t, 1), (-t, 1), (1, t), (-1, t), (t-1, t+1),
              (1-t, t+1), (t+1, t-1), (-t-1, t-1)]
    transported = set()
    for n, h in charts:
        wh, sh = n**4 + h**4, n**2 * h**2
        for sign in (-1, 1):
            forms = [mod5(wh**2 - 36*sh**2), mod5(sign*wh*sh)]
            coeffs = [int(f.nth(j)) % 5 for f in forms for j in range(9)]
            inverse = pow(next(x for x in coeffs if x), -1, 5)
            transported.add(tuple(inverse*x % 5 for x in coeffs))
    assert len(transported) == 4
    print('Symbolic Gaussian-rational lift, 125 first-order denominators, four transported pencils, and lifts through 5^13 verified.')


if __name__ == '__main__':
    main()
