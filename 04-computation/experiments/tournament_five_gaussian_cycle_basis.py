"""Exact K5 cycle-flow bases, all rational slopes and coefficient columns. Standard library."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd, isqrt

V = range(5)
E = tuple(combinations(V, 2))
F = [tuple((a*i+b) % 5 for i in V) for a in range(1, 5) for b in V]
S = list(permutations(V))
SLOPES = ((6, 4), (1, 0), (0, 1), (3, -4), (7, 4))


def check(ok, *ctx):
    if not ok:
        raise ArithmeticError(ctx)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(vectors):
    return tuple(map(sum, zip(*vectors)))


def image(p):
    return tuple((E.index(tuple(sorted((p[i], p[j])))), 1 if p[i] < p[j] else -1)
                 for i, j in E)


def renamed(t, action):
    return tuple(t[j]*s for j, s in action)


def walsh(actions):
    # One signed orbit sum per support surviving Reynolds averaging.
    orbits, visited = [], set()
    for size in range(11):
        for support in combinations(range(10), size):
            if support in visited:
                continue
            signs = {}
            valid = True
            for a in actions:
                target = tuple(sorted(a[e][0] for e in support))
                sign = (-1)**sum(a[e][1] < 0 for e in support)
                if signs.setdefault(target, sign) != sign:
                    valid = False
            visited.update(signs)
            if valid:
                orbits.append((support, signs))
    check(len(visited) == 1024)
    return orbits


def degrees(orbits):
    count = Counter(len(s) for s, _ in orbits)
    return [count[i] for i in range(11)]


def divergence(v):
    d = [0]*5
    for (a, b), w in zip(E, v):
        d[a] += w
        d[b] -= w
    return d


def cycle_projection(v):
    d = divergence(v)
    out = [5*w-d[a]+d[b] for (a, b), w in zip(E, v)]
    check(not any(divergence(out)))
    return out


def markings():
    table = {}
    for p in S:
        x, y = (tuple(int((p.index(j)-p.index(i)) % 5 == a) -
                      int((p.index(i)-p.index(j)) % 5 == a) for i, j in E)
                for a in (1, 2))
        key = tuple(sorted(tuple(abs(v) for v in u) for u in (x, y)))
        if key not in table:
            table[key] = p, x, y
        _, a, b = table[key]
        neg = lambda v: tuple(-u for u in v)
        check((x, y) in [(a, b), (b, neg(a)), (neg(a), neg(b)), (neg(b), a)])
    check(len(table) == 6)
    return list(table.values())


def row6(t, mark, p, q):
    _, x, y = mark
    a, b = dot(x, t), dot(y, t)
    u, v = p*a-q*b, q*a+p*b
    out = [u*i+v*j for i, j in zip(x, y)]
    check(not any(divergence(out)))
    return out[4:]


def gaussian(groups, t, marks, p, q):
    cols = [row6(t, m, p, q) for m in marks]
    return [add(cols[i] for i in g) for g in groups]


def pivots(mat):
    rows = {}
    for v in mat:
        y = list(map(Fraction, v))
        for j in range(len(y)):
            if not y[j]:
                continue
            if j not in rows:
                rows[j] = [u/y[j] for u in y]
                break
            y = [u-y[j]*b for u, b in zip(y, rows[j])]
    return sorted(rows)


def det(mat):
    a = [list(r) for r in mat]
    n = len(a)
    check(n and all(len(r) == n for r in a))
    sign = previous = 1
    for h in range(n-1):
        k = next((r for r in range(h, n) if a[r][h]), None)
        if k is None:
            return 0
        if k != h:
            a[h], a[k] = a[k], a[h]
            sign = -sign
        pivot = a[h][h]
        for i in range(h+1, n):
            for j in range(h+1, n):
                u = pivot*a[i][j]-a[i][h]*a[h][j]
                a[i][j], rem = divmod(u, previous)
                check(not rem)
        previous = pivot
    return sign*a[-1][-1]


def divisors(n):
    return [a for d in range(1, isqrt(n)+1) if n % d == 0 for a in {d, n//d}]


def singular_slopes(t, marks):
    rows = [[row6(t, m, p, q) for m in marks] for p, q in ((1, 0), (0, 1))]
    c = [0]*7
    for choice in product((0, 1), repeat=6):
        c[sum(choice)] += det(rows[b][j] for j, b in enumerate(choice))
    for p, q in SLOPES:
        matrix = [row6(t, m, p, q) for m in marks]
        check(sum(a*p**(6-i)*q**i for i, a in enumerate(c)) == det(matrix))
    vals = [abs(x) for x in c if x]
    check(vals)
    common = gcd(*vals)
    bad = set()
    if not c[0]:
        bad.add((1, 0))
    if not c[-1]:
        bad.add((0, 1))
    for p in divisors(vals[-1]//common):
        for v in divisors(vals[0]//common):
            if gcd(p, v) != 1:
                continue
            for q in (v, -v):
                if sum(a*p**(6-i)*q**i for i, a in enumerate(c)) == 0:
                    bad.add((p, q))
    return bad


def coefficients(t, orbits, mode="outdegree"):
    # Differentiate in the original ten variables first. Multiply linear factors
    # (1 + z*d_i*d_j) exactly, then project the vector of derivatives onto cycles.
    d = [(w+4)//2 for w in divergence(t)]
    w = [d[i]*d[j] for i, j in E]
    if mode == "centered":
        w = [(d[i]-2)*(d[j]-2) for i, j in E]
    if mode == "uniform":
        w = [1]*10
    cols = []
    for support, terms in orbits:
        k = len(support)
        partial = [[0]*10 for _ in range(k)]
        for mon, sign in terms.items():
            for e in mon:
                poly = [sign]
                for f in mon:
                    if f == e:
                        continue
                    poly = [t[f]*(x+w[f]*y) for x, y in zip(poly+[0], [0]+poly)]
                for r, x in enumerate(poly):
                    partial[r][e] += x
        for z in (0, 1, -2):
            direct = [0]*10
            for mon, sign in terms.items():
                for e in mon:
                    term = sign
                    for f in mon:
                        if f != e:
                            term *= t[f]*(1+z*w[f])
                    direct[e] += term
            check(all(sum(z**j*partial[j][e] for j in range(k)) == direct[e] for e in range(10)))
        cols.extend(cycle_projection(v)[4:] for v in partial)
    return cols


def main():
    full, affine = list(map(image, S)), list(map(image, F))
    orbits = walsh(full)
    gd = degrees(orbits)
    ad = degrees(walsh(affine))
    check(gd == [1, 0, 1, 1, 4, 1, 3, 0, 1, 0, 0])
    check(ad == [1, 0, 3, 4, 14, 10, 12, 4, 4, 0, 0])
    print("Walsh dimensions", gd, ad)
    check(sum(ad) == sum(i*a for i, a in enumerate(gd)) == 52)
    tlist = sorted({min(renamed(t, a) for a in full) for t in product((-1, 1), repeat=10)})
    marks = markings()
    check(len(tlist) == 12)
    matrices = {mode: [] for mode in ("outdegree", "uniform", "centered")}
    bad = Counter()
    dims = Counter()
    for t in tlist:
        groups = {}
        for i, (p, _, _) in enumerate(marks):
            word = renamed(t, image(p))
            label = min(renamed(word, a) for a in affine)
            groups.setdefault(label, []).append(i)
        block = gaussian(groups.values(), t, marks, 6, 4)
        I = pivots(block)
        check(len(I) == len(groups))
        for mode in matrices:
            entries = list(zip(*coefficients(t, orbits, mode)))
            matrices[mode].extend(entries[j] for j in I)
        poles = singular_slopes(t, marks)
        bad.update(poles)
        for p, q in SLOPES:
            gcols = gaussian(groups.values(), t, marks, p, q)
            rank = len(pivots(gcols))
            check(rank == len(groups)-int((p, q) in poles))
            dims[p, q] += rank
        print(''.join('1' if x > 0 else '0' for x in t), ''.join(str(e+1) for e in I), sorted(poles))
    check(bad == {(0, 1): 12, (1, 0): 3, (3, -4): 3, (7, 4): 1})
    check([dims[h] for h in SLOPES] == [52, 49, 40, 49, 51])
    print("rational slope dimensions", dict(dims))
    d = abs(det(matrices["outdegree"]))
    check(d == (2**191 * 3**6 * 5**29 * 13 * 271 * 49711 * 6516959 *
                6397258128517 * 91710762182098733))
    print("coefficient determinant", d)
    for mode, expected in (("uniform", 11), ("centered", 40)):
        rank = len(pivots(matrices[mode]))
        check(rank == expected)
        print(mode, rank)


if __name__ == '__main__':
    main()
