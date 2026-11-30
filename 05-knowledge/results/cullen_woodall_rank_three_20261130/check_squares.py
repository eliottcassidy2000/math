"""Small exact certificates for SQUARES.md. Run with Python 3."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod


def additive_legendre(n, p):
    value = pow(n % p, (p - 1) // 2, p)
    assert value in (1, p - 1)
    return int(value != 1)


def monsky_kernel(primes, even=False):
    """Enumerate the Monsky kernel for the given odd prime divisors."""
    n = len(primes)
    a = [[additive_legendre(q, p) if i != j else 0
          for j, q in enumerate(primes)] for i, p in enumerate(primes)]
    for i, row in enumerate(a):
        row[i] = sum(row) % 2

    def block(row, radicand, include_a, transpose=False):
        diagonal = additive_legendre(radicand, primes[row])
        return [(int(j == row) * diagonal + int(include_a) * (a[j][row] if transpose else a[row][j])) % 2
                for j in range(n)]

    top = [block(i, 2, False) + block(i, 2, True) for i in range(n)]
    if even:
        bottom = [block(i, 2, True, transpose=True) + block(i, -1, False) for i in range(n)]
    else:
        bottom = [block(i, -2, True) + block(i, 2, False) for i in range(n)]
    return [v for v in product((0, 1), repeat=2*n)
            if all(sum(i*j for i, j in zip(row, v)) % 2 == 0 for row in top + bottom)]


def is_square(q):
    q = F(q)
    return q >= 0 and all(isqrt(n)**2 == n for n in (q.numerator, q.denominator))


def color(q):
    return next((d for d in (1, 7, 65, 455) if is_square(q/d)), None)


rank_inputs = [((), 0), ((5,), 1), ((7,), 1), ((5, 13), 2), ((5, 7, 13), 1)]
for primes, rank in rank_inputs:
    kernel = monsky_kernel(primes)
    assert len(kernel) == 2**rank
    print(f"d={prod(primes):3}  pure 2-Selmer upper bound {rank}")

five_neighbor = F(241, 144)
assert [five_neighbor + d for d in (5, 10, 15)] == [F(k, 12)**2 for k in (31, 41, 49)]
for (u, v), z in zip(combinations((1, 2, 3), 2), [F(161, 64), F(33, 16), F(937, 144)]):
    assert [a for a in (1, 2, 3) if is_square(z+a)] == [u, v]

swapped = {None: None, 1: 7, 7: 1, 65: 455, 455: 65}
for a in range(1, 101):
    for b in range(1, 41):
        if gcd(a, b) == 1:
            q = F(a, b)
            assert color(7*q) == swapped[color(q)]
print("Verified three pairwise controls, one triple control and the sevenfold color permutation.")

# Abscissae of independent points. Their ordinate is verified up to sign.
tower_points = {
    1: (), 7: (25,), 65: (-25, -16), 455: (-441,),
    30: (-20,), 210: (-150, -90), 78: (-3,), 546: (-507, -468),
    22: (2178,), 154: (-98, 350), 1430: (F(-3146, 49),), 10010: (-5915, -1690),
    165: (240,), 1155: (-605, -539), 429: (-363,), 3003: (-1053, F(-47775, 16)),
}


def kummer(x, roots):
    return [x-r if x != r else prod(x-t for t in roots if t != r) for r in roots]


def verify_rank(d, abscissae):
    primes = [p for p in (3, 5, 7, 11, 13) if d % p == 0]
    even = d % 2 == 0
    assert d == (2 if even else 1) * prod(primes)
    assert len(monsky_kernel(primes, even=even)) == 2**len(abscissae)
    roots = (-d, 0, d)
    for x in abscissae:
        assert x not in roots and is_square(x**3 - d**2*x)
    torsion_images = [(1, 1, 1)] + [kummer(x, roots) for x in roots]
    for length in range(1, len(abscissae) + 1):
        for group in combinations(abscissae, length):
            character = [prod(c) for c in zip(*(kummer(x, roots) for x in group))]
            assert not any(all(is_square(F(c, t)) for c, t in zip(character, torsion))
                           for torsion in torsion_images)


for d, abscissae in tower_points.items():
    verify_rank(d, abscissae)
print("All 16 ranks have equal Monsky upper bounds and independent Kummer lower bounds.")
