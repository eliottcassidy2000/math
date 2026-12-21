"""Diameter orbit functions on tournaments. Pure integer/Fraction certificates."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod

V = range(5)
EDGES = tuple(combinations(V, 2))
GROUP = tuple(permutations(V))
PAIRS = tuple(product((-1, 1), repeat=10))


def check(ok, *message):
    if not ok:
        raise ArithmeticError(message)


def action(p):
    out = []
    for i, j in EDGES:
        a, b = p[i], p[j]
        out.append((EDGES.index((min(a, b), max(a, b))), 1 if a < b else -1))
    return tuple(out)


ACTIONS = [action(p) for p in GROUP]
AFF = [action([(a*i+b) % 5 for i in V]) for a in range(1, 5) for b in V]


def move(t, mapping):
    return tuple(t[k]*s for k, s in mapping)


def scores(t):
    d = [0]*5
    for (i, j), x in zip(EDGES, t):
        d[i if x > 0 else j] += 1
    return tuple(sorted(d))


def boards():
    canon = {t: min(move(t, a) for a in ACTIONS) for t in PAIRS}
    labels = sorted(set(canon.values()), key=lambda t: (scores(t), t))
    check(len(labels) == 12)
    orbit = [[move(t, a) for a in ACTIONS] for t in labels]
    histogram = Counter(len({min(move(w, a) for a in AFF) for w in row}) for row in orbit)
    check(histogram == {6: 7, 2: 5})
    print("affine types per class", sorted(histogram.items()))
    return orbit


def supports():
    # Retain one representative of each support with positive stabilizer sign.
    result = []
    for d in range(11):
        for f in combinations(range(10), d):
            if any(tuple(sorted(a[i][0] for i in f)) < f for a in ACTIONS):
                continue
            if all(prod(a[i][1] for i in f) == 1 for a in ACTIONS
                   if tuple(sorted(a[i][0] for i in f)) == f):
                result.append(f)
    deg = [len(f) for f in result]
    check(deg == [0, 2, 3, 4, 4, 4, 4, 5, 6, 6, 6, 8])
    print("invariant degrees", deg, "sum", sum(deg))
    return result


def paths(a, b):
    n = a*a+b*b
    k = -a*pow(b, -1, n) % n
    p, q = (a+b-1)//2, (a-b-1)//2
    check(n % 5 == 0 and (k*k+1) % n == 0)
    for x, y in ((p, -q), (q, p)):
        for j in range(x+1):
            site = 0
            trace = []
            for h, step, count in [(0, 1, j), (1, k if y > 0 else -k, abs(y)), (2, 1, x-j)]:
                for _ in range(count):
                    new = (site+step) % n
                    i, r = site % 5, new % 5
                    edge = EDGES.index((min(i, r), max(i, r)))
                    trace.append((edge, 1 if i < r else -1, h))
                    site = new
            check(site == (x+y*k) % n and len(trace) == a-1)
            yield trace


def rank(mat):
    rows = [[Fraction(z) for z in row] for row in mat]
    r = 0
    for j in range(len(rows[0])):
        for i in range(r, len(rows)):
            if rows[i][j]:
                rows[i], rows[r] = rows[r], rows[i]
                for k in range(r+1, len(rows)):
                    x = rows[k][j]/rows[r][j]
                    rows[k] = [s-x*t for s, t in zip(rows[k], rows[r])]
                r += 1
                break
    return r


def det(mat):
    """Fraction-free elimination with exact division and row pivoting."""
    a = [list(row) for row in mat]
    n = len(a)
    sign = prev = 1
    for j in range(n-1):
        if a[j][j] == 0:
            i = next((t for t in range(j+1, n) if a[t][j]), None)
            if i is None:
                return 0
            a[j], a[i] = a[i], a[j]
            sign *= -1
        pivot = a[j][j]
        for i in range(j+1, n):
            for k in range(j+1, n):
                v, rem = divmod(pivot*a[i][k] - a[i][j]*a[j][k], prev)
                check(rem == 0)
                a[i][k] = v
        prev = pivot
    return sign*a[-1][-1]


def leading(traces, supports):
    m = []
    for trace in traces:
        w = [0]*10
        for i, s, h in trace:
            w[i] += s*h
        m.append([sum(prod(w[a[i][0]]*a[i][1] for i in f) for a in ACTIONS)
                  for f in supports])
    return m


def visible(traces, supports):
    seen = set()
    for path in traces:
        edges = {i for i, s, h in path}
        for j, f in enumerate(supports):
            if any(all(a[t][0] in edges for t in f) for a in ACTIONS):
                seen.add(j)
    return sorted(seen)


def exponents(traces, orbit, weights=(0, 1, 2)):
    return [[Counter(sum(weights[h] for i, s, h in path if t[i] == s)
                     for t in row) for row in orbit] for path in traces]


def evaluate(table, z):
    return [[sum(n*z**k for k, n in cell.items()) for cell in row] for row in table]


def target(z):
    coeff = (2, 31, 94, 244, 344, 442, 344, 244, 94, 31, 2)
    p = sum(c*z**i for i, c in enumerate(coeff))
    return 6480*z**7*(z-1)**52*(z+1)**34*(z*z+z+1)**5*p


def main():
    orbit, basis = boards(), supports()
    traces = list(paths(11, 2))
    check(len(traces) == 12 and visible(traces, basis) == list(range(12)))
    lead = det(leading(traces, basis))
    check(lead == 2**45 * 3**11 * 5 * 13)
    print("leading determinant", lead)
    bound = sum(sum(h for _, _, h in trace) for trace in traces)
    check(bound == 120)
    table = exponents(traces, orbit)
    for z in range(-60, 61):
        check(det(evaluate(table, z)) == target(z), z)
    print("determinant verified by 121 evaluations through degree", bound)
    check(rank(evaluate(table, 1)) == 1)
    flat = exponents(traces, orbit, (1, 1, 1))
    check(rank(evaluate(flat, 2)) == 6)
    other = list(paths(11, 8))
    vis = visible(other, basis)
    check(vis == [0, 1, 2, 4, 5, 6, 7, 9])
    check(rank(leading(other, basis)) == rank(evaluate(exponents(other, orbit), 2)) == 8)
    print("125 ranks uniform at 2, weighted at 2, neutral", 6, 12, 1)
    print("185 visible supports, achieved rank", vis, len(vis))


if __name__ == "__main__":
    main()
