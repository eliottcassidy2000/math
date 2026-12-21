"""Two tournament response matrices on the ternary family of Gaussian charts."""
from collections import Counter
from math import comb, prod

import tournament_five_gaussian_diameter_pairing as g

P = 73
MOD = 2 * 20 * P * 9
check = g.check


def rotations(boards):
    # Compare the two partitions without fixing a preferred labeling.
    rows = []
    for orbit in boards:
        mask = min(sum((1 << i) for i, v in enumerate(t) if v == 1) for t in orbit)
        u = len(orbit)//len(set(orbit))
        t = orbit[0]
        arcs = {(a, b) if s > 0 else (b, a) for (a, b), s in zip(g.EDGES, t)}
        paths = [p for p in g.GROUP if all(e in arcs for e in zip(p, p[1:]))]
        op = [p for p in paths if (p[0], p[-1]) in arcs]
        c, rem = divmod(len(paths)-len(op), 5)
        check(rem == 0)
        left, right = (sum(v*v for v in Counter(p[i] for p in op).values())
                       for i in [0, -1])
        rows.append((mask, u, len(op), c, len(op)+c, left, right))
    rows.sort(key=lambda r: (r[1] != 1, *r[4:]))
    check(len({row[4:] for row in rows}) == 12)
    check([row[0] for row in rows] == [0, 41, 9, 10, 8, 4, 12, 40, 11, 2, 5, 76])
    check(all((u != 1) == (q == 3 or (q, l) == (7, 5)) for _, u, _, _, q, l, _ in rows))
    check([sum(col) for col in list(zip(*rows))[2:]] == [42, 10, 52, 96, 96])
    check([sum(120//row[1]*row[i] for row in rows) for i in (2, 3)] == [3840, 768])
    print("mask aut open cycles quotient left right")
    for row in rows:
        print(*row)


def indices():
    boards = g.boards()
    rotations(boards)
    aff = sorted({min(g.move(t, a) for a in g.AFF) for t in g.PAIRS})
    check(len(boards) == 12 and len(aff) == 52)
    supports = g.supports()
    weights = [[sum(prod(t[i] for i in f) for t in group) for f in supports]
               for group in boards]
    check(g.det(weights) % P)
    ids = {t: i for i, group in enumerate(boards) for t in group}
    groups = [sorted({g.move(t, a) for a in g.AFF}) for t in aff]
    check(sum(map(len, groups)) == len(ids) == 1024)
    return supports, groups, [weights[ids[t]] for t in aff]


def paths(m):
    p, q = 7*m-1, 5*m-1
    for x, y, n in [(p, -q, 7), (q, p, 5)]:
        for i in range(n):
            yield x, y, i*m+(m-1)//2


def step(m):
    a, b = 12*m-1, 2*m
    n = a*a+b*b
    k = -a*pow(b, -1, n) % n
    check((n % 5 == 0) == (m % 5 in (1, 2)))
    if n % 5:
        k += n*((2-k)*pow(n, -1, 5) % 5)
        n *= 5
    check((1+k*k) % n == 0 and k % 5 == (3 if m % 5 == 2 else 2))
    return n, k


def counts(m, path, period, direct=False):
    x, y, j = path
    n, k = step(m)
    site = position = 0
    data = Counter()
    for h, length, delta in [(0, j, 1), (1, abs(y), k if y > 0 else -k), (2, x-j, 1)]:
        block = length if direct else 5*period
        for r in range(block):
            repeats = (length+block-1-r)//block
            if not repeats:
                continue
            a = ((site+r*delta) % n) % 5
            b = ((site+(r+1)*delta) % n) % 5
            e = g.EDGES.index((min(a, b), max(a, b)))
            data[e, int(a < b), h, (position+r) % period] += repeats
        site = (site+length*delta) % n
        position += length+1
    check(site == (x+k*y) % n and position-1 == 12*m and sum(data.values()) == 12*m-2)
    return data


def horizontal(m, path, period):
    d = counts(m, path, period)
    if m <= 81:
        check(d == counts(m, path, period, True))
    w = [[0, 0] for _ in g.EDGES]
    c = [[0, 0] for _ in g.EDGES]
    for (e, s, h, r), count in d.items():
        w[e][s] += count*h
        c[e][s] += count*(1+r)
    return w, c


def determinant(a):
    a = [[v % P for v in row] for row in a]
    n = len(a)
    check(all(len(row) == n for row in a))
    ans = 1
    for j in range(n):
        i = next((i for i in range(j, n) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[j], a[i] = a[i], a[j]
            ans = -ans
        ans = ans*a[j][j] % P
        inv = pow(a[j][j], -1, P)
        for row in a[j+1:]:
            if row[j]:
                f = row[j]*inv % P
                for k in range(j, n):
                    row[k] = (row[k]-f*a[j][k]) % P
    return ans % P


def certificate(m, period, supports, groups, weights):
    lead, rows = [], []
    for path in paths(m):
        w, c = horizontal(m, path, period)
        ordinary = [[0]*12 for _ in range(9)]
        affine = [[0]*52 for _ in range(8)]
        for u, group in enumerate(groups):
            totals = [0]*9
            for t in group:
                b = sum(a[int(s > 0)] for a, s in zip(w, t))
                z = pow(2, sum(a[int(s > 0)] for a, s in zip(c, t)), P)
                for l in range(9):
                    coeff = comb(b % P, l) % P
                    totals[l] += coeff
                    if l < 8:
                        affine[l][u] += z*coeff
            for l in range(9):
                for i, q in enumerate(weights[u]):
                    ordinary[l][i] += q*totals[l]
        leading = []
        for i, f in enumerate(supports):
            d = len(f)
            check(all(ordinary[l][i] % P == 0 for l in range(d)))
            # Independently compute the leading coefficient by signed edge products.
            v = sum(prod((w[a[e][0]][1]-w[a[e][0]][0])*a[e][1] for e in f)
                    for a in g.ACTIONS)
            check((ordinary[d][i]-2**(10-d)*v) % P == 0)
            leading.append(ordinary[d][i])
        lead.append(leading)
        for l in range(8):
            col = [ordinary[l-r][i] if l >= r else 0 for i, f in enumerate(supports)
                   for r in range(8-len(f))]
            check(len(col) == 44)
            rows.append(col+affine[l])
    cert = determinant(lead), determinant(rows)
    check(all(cert), m, period, cert)
    return cert


def controls():
    for m, d, i, j in [(1, 1, 0, 5), (3, 2, 7, 8), (3, 3, 0, 5)]:
        def row(path):
            r = Counter()
            for (e, s, h, phase), v in counts(m, path, d, True).items():
                r[e, s, phase] += v
            return r
        p = list(paths(m))
        check(row(p[i]) == row(p[j]))
    for depth in range(6):
        m = 3**depth
        for length in (7*m, 5*m):
            children = [3*j+d for j in range(length) for d in range(3)]
            check(children == list(range(3*length)))
            check(all(3*(length-1-j)+(2-d) == 3*length-1-(3*j+d)
                      for j in range(length) for d in range(3)))
    print("periods 1,2,3 obstructed, split recursion verified")


def main():
    ix = indices()
    controls()
    check(pow(2, 9, P) == 1 and pow(3, 14, MOD) == 9)
    print("j residue step leading period-4 period-2-on-base")
    for j in range(14):
        m = pow(3, j, MOD)
        x, y = certificate(m, 4, *ix)
        z = "-"
        if m % 5 in (1, 2):
            w, z = certificate(m, 2, *ix)
            check(w == x)
        print(j, m, step(m)[1] % 5, x, y, z)


if __name__ == "__main__":
    main()
