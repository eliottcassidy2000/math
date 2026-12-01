"""Exact arithmetic for the triangle, the three old leaves and a fourth leaf."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod

D = 210
ANCHORS = (3, 3363, 6723)
LEAVES = (1, 2113, 9406)
ORIGINAL_ROOTS = ((2, 58, 82), (46, 74, 94), (97, 113, 127))


def elliptic_add(p, q):
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    u, v = q
    if x == u and y == -v:
        return None
    slope = F(3*x*x-D*D, 2*y) if p == q else F(v-y, u-x)
    z = slope*slope-x-u
    return z, slope*(x-z)-y


def triangle_point(a, b, c):
    assert a*a + b*b == c*c and a*b == 2*D
    x = F(D*(a+c), b)
    y = F(2*D*x, b)
    assert y*y == x**3 - D**2*x
    return x, y


def scaled_leaves(t):
    """Enumerate every positive integer common neighbor at square scale t^2."""
    gap = (ANCHORS[1]-ANCHORS[0])*t*t
    leaves = {}
    for lower in range(1, isqrt(gap)+1):
        upper, rem = divmod(gap, lower)
        if rem or (upper-lower) % 2:
            continue
        x, y = (upper-lower)//2, (upper+lower)//2
        z = isqrt(y*y+gap)
        leaf = x*x-ANCHORS[0]*t*t
        if z*z == y*y+gap and leaf > 0:
            leaves[leaf] = (x, y, z)
    return leaves


def normalized_triangle(roots, t):
    x, y, z = roots
    return F(z-x, 4*t), F(z+x, 4*t), F(y, 2*t)


def elliptic_checks():
    solutions = scaled_leaves(1)
    assert sorted(solutions) == list(LEAVES)
    assert tuple(solutions[v] for v in LEAVES) == ORIGINAL_ROOTS
    triples = [normalized_triangle(row, 1) for row in ORIGINAL_ROOTS]
    assert triples == [(20, 21, 29), (12, 35, 37), (F(15, 2), 56, F(113, 2))]
    points = [triangle_point(*row) for row in triples]
    assert points == [(490, 9800), (294, 3528), (240, 1800)]
    assert all(y == 32*x-5880 for x, y in points)
    assert elliptic_add(elliptic_add(*points[:2]), points[2]) is None

    P, Q = (-150, 1800), (-90, 1800)
    assert elliptic_add(points[0], (0, 0)) == Q
    assert elliptic_add(points[1], (0, 0)) == P
    assert elliptic_add(P, Q) == (240, -1800)
    assert elliptic_add(P, (Q[0], -Q[1]))[0] / D == F(128, 7)
    assert 2**31 < 6**12
    small_abscissae = set()
    for u, v in product(range(-5, 6), range(1, 6)):
        square = D*u*v*(u*u-v*v)
        if gcd(u, v) == 1 and square >= 0 and isqrt(square)**2 == square:
            small_abscissae.add(F(u, v))
    assert small_abscissae == {-1, 0, 1, F(-2, 5), F(5, 2)}
    translate = elliptic_add(Q, (D, 0))
    assert translate[0] / D == F(-2, 5)
    assert elliptic_add(translate, (0, 0))[0] / D == F(5, 2)
    for point, (_, center, _) in zip(points, ORIGINAL_ROOTS):
        assert elliptic_add(point, point)[0] == F(center, 4)**2
    for p, expected in [(11, 12), (19, 20)]:
        assert 1 + sum((y*y-x*x*x+D*D*x) % p == 0
                       for x, y in product(range(p), repeat=2)) == expected

    for t in range(1, 132):
        assert set(scaled_leaves(t)) == {v*t*t for v in LEAVES}
    t = 132
    leaves = scaled_leaves(t)
    extra = 211446577
    assert set(leaves) == {v*t*t for v in LEAVES} | {extra}
    assert leaves[extra] == (14543, 16433, 18127)
    triangle = normalized_triangle(leaves[extra], t)
    assert triangle == (F(224, 33), F(495, 8), F(16433, 264))
    fourth = triangle_point(*triangle)
    assert fourth == (F(28350, 121), F(2116800, 1331))
    assert fourth == elliptic_add(elliptic_add(Q, (P[0], -P[1])), (210, 0))
    anchors = [a*t*t for a in ANCHORS]
    assert not set(anchors) & set(leaves)
    assert all(isqrt(a+b)**2 == a+b for a in anchors for b in leaves)
    for part in (anchors, leaves):
        assert all(isqrt(a+b)**2 != a+b for a, b in combinations(part, 2))
    print("Original common neighbors", list(LEAVES), "give three collinear points", points)
    print("First new integer leaf at square scale 132^2:", extra, "roots", leaves[extra])


def arithmetic_checks():
    a, b, c = 15, 112, 113
    assert (8**2-7**2, 2*8*7, 8**2+7**2) == (a,b,c)
    assert (a+b, b+1, c+b, c-b) == (127,113,225,1)
    assert gcd(a,b) == 1 and a*a+b*b == c*c
    assert all(113 % j for j in range(2, isqrt(113)+1))
    assert pow(2,7,113) == 15 and pow(2,14,113) == 112
    assert next(k for k in range(1,114) if pow(2,k,113)==1) == 28
    assert 2**14+1 == 113*145 == 5*29*113
    assert (17**2 + 144**2, 8**2 + 9**2) == (145**2,145)
    area_triples = []
    for v in range(1, isqrt(2*840)+1):
        w, rem = divmod(2*840, v)
        h = isqrt(v*v+w*w)
        if not rem and h*h == v*v+w*w:
            area_triples.append((v,w,h))
    assert area_triples == [(15,112,113), (24,70,74), (40,42,58)]
    print("Primitive triangle and dyadic order 28 confirmed; area-840 list", area_triples)


def wheel_checks():
    dyadic = {3: 2, 5: 4, 17: 8, 257: 16}
    other = {127: 7, 43: 14, 29: 28, 113: 28, 15790321: 56, 5153: 112, 54410972897: 112}
    factors = {**dyadic, **other}
    assert prod(factors) == 2**112-1
    for p, d in factors.items():
        assert all(p % j for j in range(2, isqrt(p)+1))
        assert next(i for i in range(1, 113) if pow(2, i, p) == 1) == d
    classes = [(d//2, d) for d in dyadic.values()]
    survivors = [n for n in range(112) if all(n % d != r for r, d in classes)]
    assert survivors == list(range(0, 112, 16))
    classes.extend((n % d, d) for n, d in zip(survivors, other.values()))
    assert all(any(n % d == r for r, d in classes) for n in range(112))
    print("Period 112: dyadic classes cover 15/16; the seven remaining primes include 113.")


if __name__ == "__main__":
    arithmetic_checks()
    elliptic_checks()
    wheel_checks()
