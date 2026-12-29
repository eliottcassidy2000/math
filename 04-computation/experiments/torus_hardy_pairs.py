"""Exact pair and shell tests. Run python3 -B 04-computation/experiments/torus_hardy_pairs.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd, isqrt

DILATIONS = (1, 80, 2000, 160000)


def norm(z):
    return z[0]**2 + z[1]**2


def quotient_nums(z, w):
    a, b = z
    c, d = w
    return a*c+b*d, b*c-a*d


def gaussian_gcd(z, w):
    while norm(w):
        x, y = quotient_nums(z, w)
        n = norm(w)
        u, v = (2*x+n)//(2*n), (2*y+n)//(2*n)
        a, b = w
        rem = z[0]-a*u+b*v, z[1]-b*u-a*v
        assert norm(rem) < n
        z, w = w, rem
    return z


@lru_cache(None)
def shell(n):
    result = []
    for a in range(-isqrt(n), isqrt(n)+1):
        b = isqrt(n-a*a)
        if b*b == n-a*a:
            result.append((a, b))
            if b:
                result.append((a, -b))
    return tuple(result)


@lru_cache(None)
def biggest_square_root(z):
    # Every ideal has a generator in the closed-open first quadrant.
    for g in range(isqrt(norm(z)), 0, -1):
        for a, b in shell(g):
            if a <= 0 or b < 0:
                continue
            x, y = quotient_nums(z, (a*a-b*b, 2*a*b))
            if x % (g*g) == y % (g*g) == 0:
                return g
    raise AssertionError("unit missing")


@lru_cache(None)
def r2(n):
    return 4*sum((1 if d % 4 == 1 else -1)
                 for f in range(1, isqrt(n)+1) if n % f == 0
                 for d in {f, n//f} if d % 2)


@lru_cache(None)
def coefficient(g, k):
    # Sum of c_K over all ideals of norm g, by integer Dirichlet division.
    lhs = r2(g)//4 if g <= k else 0
    return lhs - sum(r2(d)//4*coefficient(g//d, k)
                     for d in range(2, g+1) if g % d == 0)


def recovered(n, m, k):
    g0 = gcd(n, m)
    return sum(coefficient(g, k)*r2(n//(g*g))*r2(m//(g*g))
               for g in range(1, isqrt(g0)+1) if g0 % (g*g) == 0)


@lru_cache(None)
def common(n, m):
    return [biggest_square_root(gaussian_gcd(z, w))
            for z, w in product(shell(n), shell(m))]


def W(v):
    return (int(v <= 0) - (1-v)/2) if -1 <= v <= 1 else Q(0)


def weight(n, x, h, factors):
    return sum(Q(c, q)*W((Q(n, q)-x)/h) for q, c in factors)


def direct(n, m, k):
    return sum(v <= k for v in common(n, m))


def forbidden(n, m, gap):
    return any(abs(a*n-b*m) <= gap for a, b in product(DILATIONS, repeat=2))


def verify_small():
    for n in range(1, 129):
        assert len(shell(n)) == r2(n)
    for n, m in product(range(1, 65), repeat=2):
        for k in (1, 2, 4, 8):
            assert recovered(n, m, k) == direct(n, m, k)
            if k == 8:
                assert recovered(n, m, k) == r2(n)*r2(m)
    print("all ordered pairs of labels 1..64 at K = 1, 2, 4, 8 verified")
    assert forbidden(1, 160000, 0) and forbidden(2000, 80, 0)
    assert not forbidden(1, 5, 0) and forbidden(1, 5, 4)
    assert direct(4, 8, 1) == 0 < direct(4, 8, 2)
    assert direct(25, 50, 1) > 0 and direct(25, 50, 1) < r2(25)*r2(50)
    print("distinct labels 25,50 with K = 1 and with no sieve",
          direct(25, 50, 1), r2(25)*r2(50))


def verify_window(x, h, factors):
    pool = {n for q, _ in factors
            for n in range(max(1, int(q*(x-h))), int(q*(x+h))+1)}
    weights = {n: weight(n, x, h, factors) for n in sorted(pool)
               if r2(n) and weight(n, x, h, factors)}
    print("x, h, dilations, active labels", x, h, len(factors), len(weights))
    assert W(Q(0)) == Q(1, 2) and W(Q(1)) == W(Q(-1)) == 0
    assert min(weights.values()) < 0 < max(weights.values())
    for k in (1, 3, 9):
        G = isqrt(max(weights))
        # Independent regrouping through the compact shell observable.
        dual = sum(coefficient(g, k) *
                   sum(a*r2(n//(g*g)) for n, a in weights.items()
                       if n % (g*g) == 0)**2 for g in range(1, G+1))
        full = filtered = Q(0)
        for n, m in product(weights, repeat=2):
            val = direct(n, m, k)
            assert recovered(n, m, k) == val
            term = val * weights[n] * weights[m]
            full += term
            if not forbidden(n, m, 1):
                filtered += term
        assert full == dual
        print("K, all, after deleting width-one contacts", k, full, filtered)


if __name__ == "__main__":
    verify_small()
    verify_window(Q(64), Q(8), ((1, 1),))
    # Narrow test of all four signed bands, separate from the natural width.
    verify_window(Q(2), Q(1, 8000), tuple(zip(DILATIONS, (1, -1, -1, 1))))
