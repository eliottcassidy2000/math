"""Finite checks for TORUS, SWITCHES and DIGITS. Run with python3 -B."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt


def vector(n, i):
    return [int(j == i) for j in range(n)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def rotate(v, k):
    return [v[(j-k) % len(v)] for j in range(len(v))]


def paley(v):
    p = len(v)
    squares = {i*i % p for i in range(1, p)}
    return [sum(v[(j-s) % p] for s in squares) for j in range(p)]


def det(rows):
    a = [list(map(Fraction, row)) for row in rows]
    ans = 1
    for i in range(len(a)):
        j = next(j for j in range(i, len(a)) if a[j][i])
        if i != j:
            a[i], a[j] = a[j], a[i]
            ans *= -1
        ans *= a[i][i]
        for j in range(i+1, len(a)):
            t = a[j][i] / a[i][i]
            a[j] = [x-t*y for x, y in zip(a[j], a[i])]
    return ans


def rank(rows, p=71):
    pivots = {}
    for row in rows:
        v = [x % p for x in row]
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                inv = pow(v[j], -1, p)
                pivots[j] = [(x*inv) % p for x in v]
                break
            v = [(x-v[j]*y) % p for x, y in zip(v, pivots[j])]
    return len(pivots)


def distance(n, a, b):
    def norm(x):
        return min(x % n, -x % n)**2
    return [norm(a*i)+norm(b*i) for i in range(1, n//2+1)]


assert distance(11, 2, 1) == [5, 20, 34, 25, 26]
assert distance(11, 1, 8) == [10, 29, 13, 17, 41]
assert [(i, v) for i, v in enumerate(distance(55, 1, 8), 1) if v <= 50] == [(7, 50)]
assert {(i, j) for i, j in product(range(11), repeat=2)
        if (2*i+7*j) % 11 == (3*i+5*j) % 11 == 0} == {(2*j % 11, j) for j in range(11)}
assert {(i, j) for i, j in product(range(55), repeat=2)
        if (8*i-j) % 55 == (7*j-i) % 55 == 0} == {(k, 8*k % 55) for k in range(55)}
assert 8*4 % 11 == 10 and (-8)**3 % 71 == 56
print("Nearest steps up to sign on ker W, subgroup, full kernel: 1 1 7")

for p in (11, 23):
    for i in range(1, p):
        v = sub(vector(p, i), vector(p, 0))
        r = paley(v)
        assert all(x+y+(p+1)//4*z == 0 for x, y, z in zip(paley(r), r, v))

squares = [pow(9, j, 11) for j in range(5)]
ell = [0]*11
rows = []
for j, s in enumerate(squares):
    ell[s] = ell[8*s % 11] = pow(25, j, 71)
    v = sub(vector(11, s), vector(11, 8*s % 11))
    rows.extend([v[1:], paley(v)[1:]])
assert abs(det(rows)) == 71
assert ell == [0, 1, 5, 5, 57, 54, 25, 54, 1, 25, 57]
for i in range(11):
    assert (ell[9*i % 11]-25*ell[i]) % 71 == 0
    assert (sum(ell[(i+s) % 11] for s in squares)-56*ell[i]) % 71 == 0
assert rank(rotate(ell, k) for k in range(11)) == 5
extended = [ell[i//5] if i % 5 == 0 else 0 for i in range(55)]
translations = [rotate(extended, k) for k in range(55)]
affine = translations + [[v[8*i % 55] for i in range(55)] for v in translations]
extra = extended[:]
extra[0], extra[1], extra[5] = extra[1], extra[5], extra[0]
dims = [rank(translations), rank(affine), rank(affine+[rotate(extra, k) for k in range(55)])]
assert dims == [25, 50, 54]
print("Index", abs(det(rows)), "D, R, D^2 = 25 56 57, spans", dims)

assert {pow(2, i, 23) for i in range(11)} == {i*i % 23 for i in range(1, 23)}
w = [int(i in (0, 1, 2, 3))-int(i in (4, 7, 10, 12)) for i in range(23)]
assert all(x % 2 == 0 for x in paley(w))
for v, div, scale, target in [(sub(vector(23, 1), vector(23, 0)), 1, 2, (1, 1, 6)),
                              (w, 2, 4, (2, 1, 3))]:
    u = [-x//div for x in paley(v)]
    gram = (sum(x*x for x in v), 2*sum(x*y for x, y in zip(v, u)), sum(y*y for y in u))
    assert gram == tuple(scale*x for x in target)
for n, target in [(11, [(1, 5), (2, 3)]), (23, [(1, 11), (2, 7), (3, 5)])]:
    assert [(x, y) for x in range(1, n) for y in range(x+1, n) if x+y+x*y == n] == target
for a, b, c in [(1, 1, 6), (2, 1, 3), (2, -1, 3)]:
    values = {a*x*x+b*x*y+c*y*y for x, y in product(range(-7, 8), repeat=2)}
    assert not values.intersection({11, 14, 15})
    if a == 1:
        assert {8, 9, 12} <= values

counts = Counter()
for a, b, c, d, e, f in product(range(2), repeat=6):
    size = len({((a*x+b*y+e) % 2, (c*x+d*y+f) % 2) for x, y in product(range(2), repeat=2)})
    counts[size] += 1
    if b == c and d == (a+b) % 2:
        assert size in (1, 4)
assert counts == {1: 4, 2: 36, 4: 24}
print("Discriminant -23 forms and parent pairs checked, affine counts", dict(sorted(counts.items())))

for p in (3, 5, 7, 11, 13, 17, 19, 23, 31, 71):
    pairs = list(product(range(1, p), repeat=2))
    q = sum(i*j//p for i, j in pairs)
    delta = sum((i-j+p-1)//p for i, j in pairs)
    counts = (q+delta, q, 3*q-delta)
    assert counts == tuple((p-2)*(p-1)*x//4 for x in (p+1, p-1, 3*p-5))
    if p == 11:
        assert counts == (270, 225, 630)
assert [(i, j) for i in range(1, 19) for j in range(i, 19) if i*i+j*j == 346] == [(11, 15)]
for d in (3, 7, 31, 57):
    t = isqrt(4*d-3)
    assert t*t+(2*d-2)**2 == (2*d-1)**2
    assert (15 % t == 0) == (d != 31)


def sequence(u):
    a, b = 1, 2
    for _ in range(222):
        yield a
        a, b = b, (b+u*a) % 121


v, w = map(list, (sequence(30), sequence(56)))
assert [i for i, (x, y) in enumerate(zip(v, w)) if x % 11 == y % 11 == 0] == [18, 128]
assert w[110:112] == [1, 2] and all(w[8+10*m] == 66*m % 121 for m in range(22))
assert w[18] == 66 and 56*w[17] % 11 == 1
print("p=11 A,C,B = 270 225 630, formal degrees 31 57, G_18(56) mod 121 =", w[18])

c = [0, 1, 0, 1, 2, 3, 2, 1, 0, 1, 0]
C = [rotate(c, j) for j in range(11)]
deltas = [sub(v, rotate(v, 1)) for v in C]
assert abs(det([sub(v, c)[1:] for v in C[1:]])) == 11**4
floor_rows = []
for j in range(1, 6):
    a = j**3//11 + (11-j)**3//11
    b = sum((i*j)//11+(i*(11-j))//11 for i in range(1, 11))
    h = sum(x**3 <= 11*y for x in (j, 11-j) for y in range(1, 91))
    r = sum(x*x for x in sub(C[j], c))
    assert b == 45 and h-a == 6*(r-10) and r == j*(11-j)
for s in squares:
    v = sub(vector(11, s), vector(11, 8*s % 11))
    z = sub(deltas[s], deltas[8*s % 11])
    assert z == [2*x+y for x, y in zip(paley(v), v)]
    floor_rows.extend([v[1:], z[1:]])
assert abs(det(floor_rows)) == 32*71
readout = [sum(x*y for x, y in zip(ell, row)) % 71 for row in C]
assert (readout[1], readout[8]) == (56, 63)
assert all((u-v-113*x) % 71 == 0 for u, v, x in zip(readout, rotate(readout, -1), ell))
print("Floor indices", abs(det([sub(v, c)[1:] for v in C[1:]])), abs(det(floor_rows)),
      "first difference scalar", 113 % 71)

possible = [(m, d) for m in range(1, 39) for d in range(1, m+1)
            if d*m >= 56 and (d-1)*m <= 38]
assert {d for _, d in possible} == {2, 3} and max(m for m, d in possible if d == 3) == 19
assert {t for t in range(2, 57) if (56+t-2)//(t-1) < t
        and t*((56+t-2)//(t-1)) <= 60} == {15, 20, 29, 30}
print("Deletion support bounds checked")
