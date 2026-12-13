"""Exact checks for marked Weierstrass abscissae and odd tournament covers."""
from itertools import combinations, product
from math import gcd


def add(left, right, a, p):
    if left is None or right is None:
        return left if right is None else right
    x, y = left
    u, v = right
    if x == u and (y + v) % p == 0:
        return None
    if left == right:
        slope = (3 * x * x + a) * pow(2 * y, -1, p)
    else:
        slope = (y - v) * pow(x - u, -1, p)
    z = (slope * slope - x - u) % p
    return z, (slope * (x - z) - y) % p


def marked_curves():
    total = 0
    for p, (a, b) in product((7, 11, 13, 17, 19), ((-1, 1), (0, 3), (2, 3))):
        if (4 * a**3 + 27 * b**2) % p == 0:
            continue
        points = [None] + [(x, y) for x, y in product(range(p), repeat=2)
                           if (y*y - x**3 - a*x - b) % p == 0]
        for u, v in (pt for pt in points if pt and pt[1]):
            pairs = set()
            for pt in points:
                shifted = add(pt, (u, v), a, p)
                x = None if pt is None else pt[0]
                z = None if shifted is None else shifted[0]
                pairs.add((x, z))
                if x is not None and z is not None:
                    h = (x + u) * (x*u + a) + 2*b
                    term = (x*u - a)**2 - 4*b*(x + u)
                    assert ((x-u)**2 * z*z - 2*h*z + term) % p == 0
                    assert (4*h*h - 4*(x-u)**2 * term
                            - 16*v*v*(x**3 + a*x + b)) % p == 0
                    if x != u:
                        assert (h - z*(x-u)**2 - 2*v*pt[1]) % p == 0
            assert len(pairs) == len(points)
            total += len(pairs)
    return total


def centered(x, n):
    return (x + n//2) % n - n//2


def signed_metric(adj):
    n = len(adj)
    degrees = {sum(row) for row in adj}
    assert degrees == {n//2}
    values = [[0]*n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        u, v = (i, j) if adj[i][j] else (j, i)
        price = sum(adj[v][k] and adj[k][u] for k in range(n))
        assert 2*price == sum((adj[u][k] or u == k) != (adj[v][k] or v == k)
                              for k in range(n))
        values[u][v], values[v][u] = price, -price
    return values


def circular(n):
    return [[centered(j-i, n) > 0 for j in range(n)] for i in range(n)]


def check_cyclic_modules():
    tested = 0
    for n in range(3, 16, 2):
        for choices in product((1, -1), repeat=n//2):
            jumps = {i*s % n for i, s in enumerate(choices, 1)}
            adj = [[(j-i) % n in jumps for j in range(n)] for i in range(n)]
            metric = signed_metric(adj)
            signs = [int(x in jumps) - int(-x % n in jumps) for x in range(n)]
            for step in range(1, n):
                length = n // gcd(step, n)
                base = [signs[t*step % n] for t in range(length)]
                changes = sum(a != b for a, b in zip(base[1:length//2],
                                                       base[2:length//2+1]))
                intrinsic = 1 + changes
                outside = 0
                for j in range(1, gcd(step, n)):
                    row = [signs[(j+t*step) % n] for t in range(length)]
                    outside += sum(a != b for a, b in zip(row, row[1:] + row[:1]))
                assert abs(metric[0][step]) == intrinsic + outside//2
            steps = [i for i in range(n) if metric[0][i] == 1]
            assert len(steps) <= 1
            if steps:
                cycle = [0]
                while (v := (cycle[-1] + steps[0]) % n) != 0:
                    cycle.append(v)
                for j in range(n):
                    if j not in cycle:
                        assert len({adj[i][j] for i in cycle}) == 1
                expected = circular(len(cycle))
                assert [[adj[i][j] for j in cycle] for i in cycle] == expected
            tested += 1
    return tested


def nim_values(metric, target=0):
    values = [0]*len(metric)
    for u in sorted(range(len(values)), key=lambda i: abs(metric[i][target])):
        options = {values[v] for v in range(len(values))
                   if metric[u][v] > 0 and abs(metric[v][target]) < abs(metric[u][target])}
        while values[u] in options:
            values[u] += 1
    return values


def check_nim():
    for n in range(3, 34, 2):
        metric = signed_metric(circular(n))
        assert nim_values(metric) == [max(0, row[0]) for row in metric]
    for n in (3, 7, 11, 19):
        squares = {x*x % n for x in range(1, n)}
        metric = signed_metric([[(j-i) % n in squares for j in range(n)] for i in range(n)])
        assert nim_values(metric) == [int(row[0] > 0) for row in metric]
    word = '111010001110100111010111011110111111'
    adj = [[False]*9 for _ in range(9)]
    for (i, j), bit in zip(combinations(range(9), 2), word, strict=True):
        adj[i][j], adj[j][i] = bit == '1', bit == '0'
    metric = signed_metric(adj)
    assert (metric[0][5], metric[5][1], metric[0][1]) == (3, 3, 2)
    assert any((value == 0) != (row[0] <= 0)
               for value, row in zip(nim_values(metric), metric))


def check_flex_plane():
    points = list(product(range(3), repeat=2))
    def neg(point):
        return tuple(-v % 3 for v in point)
    reps = [point for point in points if point < neg(point)]
    lines = {}
    for choices in product((-1, 1), repeat=len(reps)):
        positive = {pt if sign > 0 else neg(pt) for pt, sign in zip(reps, choices)}
        metric = signed_metric([[((x-u) % 3, (y-v) % 3) in positive
                                 for x, y in points] for u, v in points])
        line = tuple(points[j] for j in range(1, 9) if abs(metric[0][j]) == 1)
        assert len(line) == 2 and line[0] == neg(line[1])
        lines[line] = lines.get(line, 0) + 1
        for i, j, k in combinations(range(9), 3):
            sides = sorted(abs(metric[a][b]) for a, b in [(i, j), (j, k), (k, i)])
            assert sides[1] == sides[2]
        assert nim_values(metric) == [(1 if row[0] == 1 else 2 if row[0] == 3 else 0)
                                      for row in metric]
    assert len(lines) == 4 and set(lines.values()) == {4}


def check_covers():
    for n, q in product((3, 5, 7, 9, 19), (3, 5)):
        s = q//2
        lifted = signed_metric(circular(n*q))
        lex_adj = [[centered(j % n - i % n, n) > 0 if i % n != j % n
                    else centered(j//n - i//n, q) > 0 for j in range(n*q)]
                   for i in range(n*q)]
        lex = signed_metric(lex_adj)
        for i, j in product(range(n), repeat=2):
            r = centered(j-i, n)
            values = [lifted[i][j+k*n] for k in range(q)]
            assert sorted(values) == [r+n*h for h in range(-s, s+1)]
            assert sum(values) == q*r
            base_sign = (r > 0) - (r < 0)
            assert sum((x > 0) - (x < 0) for x in values) == base_sign
            if r:
                assert all(lex[i][j+k*n] == q*r for k in range(q))
        assert [j for j in range(n*q) if lifted[0][j] == 1] == [1]
        assert [j for j in range(n*q) if lex[0][j] == 1] == [n]


if __name__ == "__main__":
    print("Marked projective point pairs verified:", marked_curves())
    print("Cyclic tournaments checked for module criterion:", check_cyclic_modules())
    check_covers()
    print("Signed counts and skew adjacency verified on ten odd covers and ten lexicographic products.")
    check_nim()
    check_flex_plane()
    print("Pole and coset corrections, target Nim values, and all sixteen flex-plane kernels passed.")
