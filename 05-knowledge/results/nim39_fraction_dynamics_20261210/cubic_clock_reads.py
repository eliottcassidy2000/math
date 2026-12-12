"""Replay the folded cubic sign count, the two interlaced witnesses, and the clock identities."""

from itertools import product
from functools import reduce
from operator import xor


def section_tables(h):
    n = 1 << h
    mask = n - 1

    def parity(x):
        y = 0
        for j in range(h):
            bit = x & 1
            y |= bit << j
            x = (3*x + 1)//2 if bit else x//2
        return y

    return tuple(
        [parity((x-z)*pow(s, -1, n) & mask) for x in range(n)]
        for s, z in [(9, 2), (27, 14)]
    )


def solution_count(columns, target):
    """Number of binary flag vectors whose column XOR is the given syndrome."""
    basis = {}
    for v in columns:
        while v:
            bit = v.bit_length()
            if bit not in basis:
                basis[bit] = v
                break
            v ^= basis[bit]
    while target:
        bit = target.bit_length()
        if bit not in basis:
            return 0
        target ^= basis[bit]
    return 1 << (len(columns) - len(basis))


def sign_census(h):
    n = 1 << h
    f2, f3 = section_tables(h)
    mask = n - 1
    rows = []
    for m in range(n//2 + 1):
        pos, neg = (m-4) & mask, (-m-4) & mask
        raw = lambda x: (x, (3*x+8) & mask)
        values = [tuple(f2[x] | (b << h) for b in raw(x)) for x in (pos,neg)]
        assert f2[pos] == f3[raw(pos)[1]]
        rows.append((values[0], tuple(a ^ b for a,b in zip(*values)), pos != neg))
    sums = [0,0]
    for block in product(rows, repeat=4):
        for j in (0,1):
            target = reduce(xor, (row[0][j] for row in block))
            columns = [row[1][j] for row in block if row[2]]
            sums[j] += solution_count(columns, target)
    direct = [
        sum(f[a]^f[b]^f[c]^f[a^b^c] == 0 for a,b,c in product(range(n),repeat=3))
        for f in (f2, f3)
    ]
    assert sums == direct
    print(h, 'ordered full counts', sums)


def interlaces(plane):
    assert len(set(plane)) == 4 and reduce(xor, plane) == 0
    masks = [plane[0] ^ u for u in plane[1:]]
    return not any((x & -x) > y for x in masks for y in masks)


def witnesses():
    f, _ = section_tables(5)
    for output, expected in [((2,9,17,26), (0,16)), ((2,15,23,26), (16,0))]:
        raw2 = [f.index(y) for y in output]
        raw3 = [(3*x + 8) % 32 for x in raw2]
        labels = [min((x+4) % 32, (-x-4) % 32) for x in raw2]
        assert sorted(labels) == [0,5,8,13]
        assert (reduce(xor, raw2), reduce(xor, raw3)) == expected
        assert interlaces(output) and interlaces(raw2 if not expected[0] else raw3)
        print('interlaced', output, 'XORs', expected, 'folds', sorted(labels))


def clocks():
    for p,order,u,v in ((19,18,17,17),(37,3,2,2),(61,15,17,43)):
        t = 4*pow(3,-1,p) % p
        def trace(k):
            return (pow(t,k,p) + pow(t,-k,p)) % p
        assert (trace(9),trace(27)) == (u,v)
        assert next(k for k in range(1,p) if pow(t,k,p) == 1) == order
    for p,j in ((7,0),(19,2),(109,3)):
        assert next(k for k in range(4) if (4**(3**k) + 3**(3**k)) % p == 0) == j
        assert (4**(3**j) + 3**(3**j)) % (p*p) != 0
    assert 4**27 + 3**27 == 7*13*19*109*163*3727*157411


def polynomial_identities():
    import sympy as sp
    x, a, b, t = sp.symbols('x a b t')
    C = 4*a**3 + 27*b
    p = x**3 + a*x*x + b
    E = x**3 + (a*x-b)**2
    dual = x**3 + a*a*x*x + 18*a*b*x + 16*a**3*b - 27*b*b
    X = x - 4*a*b/x + 4*b*b/x**2
    assert sp.factor(sp.discriminant(p,x)) == sp.factor(-b*C)
    assert sp.factor(sp.diff(X,x)**2*E - dual.subs(x,X)) == 0
    for curve, expected in ((E,-16*b**3*C), (dual,-16*b*C**3)):
        assert sp.factor(16*sp.discriminant(curve,x)-expected) == 0
    Q = x**3 - x
    assert sp.expand(4 - 27*Q*Q - (4-3*x*x)*(3*x*x-1)**2) == 0
    assert sp.expand(2-(t**3-3*t) - (2-t)*(t+1)**2) == 0


if __name__ == '__main__':
    for h in range(2,5):
        sign_census(h)
    witnesses()
    clocks()
    polynomial_identities()
    print('Clock and polynomial identities passed.')
