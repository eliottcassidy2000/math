"""Exact finite tests for the Catalan, Moore and Fibonacci notes. No third-party imports."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, gcd, isqrt, prod

LIMIT = 100_000
W = (2, 3, 6, 18, 36)


def prime_divisors(bound):
    table = list(range(bound + 1))
    for p in range(2, isqrt(bound) + 1):
        if table[p] == p:
            for i in range(p * p, bound + 1, p):
                if table[i] == i:
                    table[i] = p
    return table


SPF = prime_divisors(LIMIT + 5)


def vector(n):
    """Finite prime-exponent map of a positive integer."""
    row = {}
    while n > 1:
        p = SPF[n]
        row[p] = row.get(p, 0) + 1
        n //= p
    return row


def eliminate(a, b, x=1, y=1):
    result = {p: x * e for p, e in a.items()}
    for p, e in b.items():
        result[p] = result.get(p, 0) - y * e
    return {p: e for p, e in result.items() if e}


def rank(rows):
    """Eliminate leading primes over Q by nonzero integer scaling."""
    basis = {}
    for r in rows:
        while r:
            p = min(r)
            if p not in basis:
                basis[p] = r
                break
            s = basis[p]
            r = eliminate(r, s, s[p], r[p])
    return len(basis)


def translates():
    laws = {3: [(1, -1, -1, 1), (0, 3, 0, -2)],
            5: [(3, 0, 1, -3)], 15: [(8, 5, -4, -8)]}
    profile = Counter()
    exceptions, moore = [], []
    for t in range(2, LIMIT + 1):
        labels = (t, t + 1, t + 3, t + 5)
        v = list(map(vector, labels))
        r = rank(v)
        s = rank([eliminate(b, a) for a, b in zip(v, v[1:])])
        profile[r, s] += 1
        if r < 4:
            exceptions.append(t)
        assert s == (2 if t == 3 else 3)
        assert (r < 4) == (prod(labels[1:]) % t == 0)
        if t in laws:
            assert r == 4 - len(laws[t])
            for law in laws[t]:
                assert prod(Fraction(i) ** j for i, j in zip(labels, law)) == 1
        if t % 2:
            d = (t * t + 3) // 4
            f, remainder = divmod(t * d * d + d * (d - 2), 2 * t)
            if remainder == 0:
                assert 0 < f < d * d
                moore.append((t, d, f, d * d - f))
    assert exceptions == list(laws) == [row[0] for row in moore]
    print(f"2 <= t <= {LIMIT}, (rank, difference rank) counts {sorted(profile.items())}")
    print(f"Rank exceptions {exceptions}. Integral (gap, degree, f, g) {moore}")


def arcs_and_seeds():
    cap = 200
    sums, products = set(), set()
    for a, b in combinations(range(1, cap + 1), 2):
        if a + b <= cap:
            sums.update([(a, a + b), (b, a + b)])
        if a >= 2 and a * b <= cap:
            products.update([(a, a * b), (b, a * b)])
    assert products - sums == {(x, 2 * x) for x in range(3, cap // 2 + 1)}
    print(f"Strict shadows through {cap}, missing product arcs {len(products - sums)}")
    switches, primitive, units = 0, 0, []
    for a, b in combinations(range(2, 129), 2):
        x, y = a + b, 2 * a + b
        h, k = (a + y) - (b + x), a * y - b * x
        assert (h, k) == (2 * a - b, 2 * a * a - b * b)
        assert (h * k < 0) == (2 * a * a < b * b and b < 2 * a)
        if h * k < 0:
            switches += 1
            assert 2 * b * b < x * x and x < 2 * b
        if (h, k) == (1, -1):
            units.append((a, b))
        if gcd(a, b) == 1:
            primitive += 1
            assert rank(map(vector, (a, b, x, y))) == 4
        q = b - a
        assert multiply(multiply(U, ((a, y), (b, x))), P) == pencil(b, q)
        assert multiply(pencil(b, -q), pencil(b, q)) == pencil(b*b - q*q, -q*q)
    assert units == [(2, 3)]
    print(f"2 <= a < b <= 128, reversals {switches}, primitive {primitive}, unit gaps {units}")


def shells():
    # Construct the actual breadth-first shells by polynomial multiplication.
    rows = [[1], [2, 1]]
    for _ in range(2, 41):
        p = rows[-1]
        rows.append([x + y for x, y in zip(p + [0], [0] + p)])
    for d, row in enumerate(rows):
        for k, coeff in enumerate(row):
            assert coeff == comb(d, k) + (comb(d-1, k) if d else 0)
            ball = sum(r[k] for r in rows[k:d + 1])
            assert ball == comb(d, k) + 2 * comb(d, k + 1)
    values = {}
    for u in (1, *W, 56):
        a, b = 1, 2
        for n in range(len(rows)):
            g = sum(rows[n-k][k] * u**k for k in range(n // 2 + 1))
            assert g == a
            values[n, u] = g
            a, b = b, b + u*a
        assert gcd(*(values[n, u] - values[n, 1] for n in range(41))) == u - 1
    assert [values[n, u] for n, u in [(4, 1), (3, 2), (2, 6), (1, 18)]] == [8, 8, 8, 2]
    for n in range(41):
        assert 5 * values[n, 56] == 3 * values[n, 2]**3 + 2 * (-7)**n
        assert values[n, 6] * 5 == 4 * 3**n + (-2)**n
    print("Closed forms at weights 6 and 56 through N=40")
    print("All shell and ball coefficients through D=40. Diagonals N=0..40 at u=1,2,3,6,18,36,56")


U = ((0, 1), (-1, 1))
P = ((1, 2), (0, -1))


def pencil(a, b):
    """a I + b F, with F the Fibonacci matrix."""
    return ((a, b), (b, a + b))


def multiply(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in zip(*b)) for r in a)


def det(matrix):
    size = len(matrix)
    return sum((-1)**sum(i > j for i, j in combinations(p, 2)) *
               prod(matrix[i][p[i]] for i in range(size)) for p in permutations(range(size)))


def logs():
    c = pencil(3, -1)
    assert multiply(c, c) == pencil(10, -5)
    power = pencil(1, 0)
    for step in range(9):
        assert [2**max(i, 0)*3**max(j, 0) > 2**max(-i, 0)*3**max(-j, 0)
                for i, j in power] == [True, step < 6]
        power = multiply(power, c)
    assert [(v.get(2, 0) + 3*v.get(3, 0)) % 5 for v in map(vector, W)] == [1, 3, 4, 2, 3]

    def index(pairs):
        rows = [eliminate(vector(a), vector(b)) for a, b in pairs]
        return abs(det([[r.get(p, 0) for p in [2, 3, 5, 7]] for r in rows]))

    indices = [index([(6, 1), (18, 1), (15, 8), (14, 9)]),
               index([(8, 3), (8, 5), (9, 2), (9, 7)])]
    assert indices == [1, 5]
    assert rank(map(vector, W)) == 2
    discs = [1+4*u for u in (1, *W)]
    assert [(1+isqrt(d))//2 for d in discs if isqrt(d)**2 == d] == [2, 3]
    radicals = [d for d in discs if isqrt(d)**2 != d]
    for size in range(1, len(radicals)+1):
        for group in combinations(radicals, size):
            value = prod(group)
            assert isqrt(value)**2 != value
    print(f"Log lattice indices {indices}, first sign switch 6, independent square classes {radicals}")


def orbit():
    n, sums, orbit_terms = 2, [], []
    for j in range(12):
        orbit_terms.append(n)
        nxt = n*n - 1
        d, e = nxt-n, nxt+n
        assert d == prod(sums) and gcd(d, e) == 1
        assert det(pencil(n, -1)) == d and det(pencil(n, 1)) == e
        assert multiply(pencil(n, -1), pencil(n, 1)) == pencil(nxt, -1)
        midpoint = n*(n+1)//2
        assert nxt*(nxt+1)//2 == n*(n-1)*midpoint
        assert (midpoint == n*(n-1)) == (2*nxt-1 == n*(2*n-1)) == (j == 1)
        assert (15 % (2*n - 1) == 0) == (j < 3)
        sums.append(e)
        n = nxt
    assert gcd(prod(orbit_terms), prod(sums)) == 1
    assert sum(Fraction(1, i) for i in W) == Fraction(13, 12)
    assert sum(Fraction(1, i) for i in (2, 3, 12, 18, 36)) == 1
    print(f"Orbit j=0..11, first four indices {orbit_terms[:4]}, first four new factors {sums[:4]}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    translates()
    arcs_and_seeds()
    shells()
    logs()
    orbit()
    print("All finite exact checks passed. No numerical logarithms or external Lean checks used.")
