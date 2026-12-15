"""Fixed carry and histogram repairs for all 377 guarded twelve-site words."""
from collections import defaultdict
from itertools import combinations, product


def triple(word):
    return tuple(map(int, word))


def pair(q):
    x, y, z = q
    return x+y, x+z, y+z


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def words():
    for mask in range(1 << 12):
        if mask & (mask >> 1):
            continue
        u, v = 1, 1
        n = B = 0
        count = [0, 0, 0]
        for j in range(12):
            if mask & (1 << j):
                n += u
                B += v
                count[j % 3] += 1
            u, v = u+v, u
        q = tuple(c//2 for c in count)
        b = tuple(c % 2 for c in count)
        assert ((n % 2), (B % 2)) == (b[0] ^ b[2], b[0] ^ b[1])
        yield n, B, q, b


def bank(modulus, absolute, histogram=False):
    reports = defaultdict(set)
    for n, B, q, b in words():
        key = (n % modulus, B % modulus, b if absolute else None)
        reports[key].add((q, b) if histogram else q)
    vertices = sorted(set().union(*reports.values()))
    edges = set().union(*(set(combinations(sorted(g), 2)) for g in reports.values()))
    summary = len(reports), max(map(len, reports.values())), len(vertices), len(edges)
    return vertices, edges, summary


def separates(edges, read):
    return all(read(x) != read(y) for x, y in edges)


def clique(edges, rows):
    return all(tuple(sorted(p)) in edges for p in combinations(rows, 2))


def linear(edges, m, coords):
    return [h for h in product(range(m), repeat=3)
            if separates(edges, lambda q: dot(h, coords(q)) % m)]


def carry_checks():
    v, oriented, stats = bank(10, True)
    vv, relative, stats_r = bank(10, False)
    print("known endpoints / only units", stats, stats_r)
    assert v == vv and len(v) == 11 and stats == (182, 5, 11, 32)
    assert stats_r == (100, 5, 11, 37)
    assert bank(5, True)[1] == oriented
    assert bank(16, True)[1] - oriented == {(triple("000"), triple("200"))}
    assert bank(16, False)[1] <= relative
    assert oriented <= relative
    assert {("".join(map(str, x)), "".join(map(str, y))) for x, y in relative-oriented} == {
        ("000", "002"), ("000", "020"), ("000", "111"), ("000", "200"), ("001", "110")}
    six = list(map(triple, ("000", "001", "010", "011", "100", "101")))
    assert clique(oriented, six) and clique(relative, six + [triple("111")])
    assert separates(oriented | bank(16, True)[1], lambda q: dot(pair(q), (0, 2, 1)) % 6)
    assert set(linear(oriented, 6, tuple)) == {(2, 1, 3), (4, 5, 3)}
    assert separates(relative, dict(zip(v, map(int, "01123245663"))).get)
    assert separates(relative, lambda q: dot(pair(q), (-1, 3, 2)) % 9)
    assert separates(relative, lambda q: dot(q, (4, 2, 1)) % 10)
    assert all(2*dot(q, (4, 2, 1)) == dot(pair(q), (5, 3, -1)) <= 16 for q in v)
    binary = list(product(range(2), repeat=3))
    assert set(combinations(binary, 2)) - relative == {(triple("110"), triple("111"))}
    for m, expected in ((7, (0, 0)), (8, (0, 0)), (9, (6, 6)), (10, (16, 0))):
        assert (len(linear(relative, m, tuple)), len(linear(relative, m, pair))) == expected
    bits = list(product(range(3), range(2)))
    for edges, minimum in ((oriented, 4), (relative, 5)):
        def legal(bank):
            return separates(edges, lambda q: tuple(pair(q)[i] >> j & 1 for i, j in bank))
        feasible = [s for k in range(7) for s in combinations(bits, k) if legal(s)]
        assert min(map(len, feasible)) == minimum
        assert legal([(1, 0), (2, 0), (1, 1), (2, 1)] + ([(0, 1)] if minimum == 5 else []))
        print("minimum literal bits", minimum, "optimal choices", sum(len(s)==minimum for s in feasible))


def exact_colors(edges, size):
    """Exhibit both bounds by searching for one clique and one coloring."""
    graph = defaultdict(set)
    for x, y in edges:
        assert x != y
        graph[x].add(y)
        graph[y].add(x)

    def search(left, needed):
        if needed == 0:
            return []
        while len(left) >= needed:
            u = left.pop()
            witness = search([v for v in left if v in graph[u]], needed-1)
            if witness is not None:
                return witness + [u]
        return None

    witness = search(sorted(graph), size)
    assert witness is not None and clique(edges, witness)
    labels = {x: i for i, x in enumerate(witness)}
    while len(labels) < len(graph):
        remaining = sorted(set(graph) - set(labels))
        def forbidden(x):
            return {labels[y] for y in graph[x] if y in labels}
        z = max(remaining, key=lambda x: (len(forbidden(x)), len(graph[x])))
        labels[z] = min(set(range(size)) - forbidden(z))
    assert separates(edges, labels.get)


def histogram_checks():
    bank_known = bank(10, True)[1]
    vertices, edges, stats = bank(10, False, True)
    assert stats == (100, 5, 48, 172)
    assert len(vertices) == 48
    exact_colors(edges, 8)
    assert separates(edges, lambda w: (2*dot(pair(w[0]), (0, 2, 1)) + w[1][0]) % 12)
    forced = {tuple(sorted((b, c))) for (p, b), (q, c) in edges if p == q}
    assert len(forced) == 4
    for tail in product(range(2), repeat=3):
        def collapse(q, b):
            x, y, z = b
            return q, x ^ (0, *tail)[2*(x ^ y) + (x ^ z)]
        compressed = {tuple(sorted((collapse(*x), collapse(*y)))) for x, y in edges}
        exact_colors(compressed, 10)
    print("full histogram colors 8, all eight orientation-bit conventions 10")

    # Normalize the difference b-b' to have first coordinate +1.
    # The admissible endpoint weights must avoid all forbidden offsets.
    for target in ("q", "histogram"):
        shifts = defaultdict(set)
        for (p, b), (q, c) in edges:
            if b == c or (target == "q" and p == q):
                continue
            sign = b[0]-c[0]
            assert abs(sign) == 1
            shifts[tuple(sign*(i-j) for i, j in zip(b, c))].add(
                tuple(sign*(i-j) for i, j in zip(pair(p), pair(q))))
        totals = {}
        for m in range(6, 13):
            count = 0
            for h in linear(bank_known, m, pair):
                bad = {v: {(-dot(h, a)) % m for a in diffs} for v, diffs in shifts.items()}
                if any(len(g) == m for g in bad.values()):
                    continue
                count += sum(all(dot(t, v) % m not in g for v, g in bad.items())
                             for t in product(range(m), repeat=3))
            totals[m] = count
        print("cyclic a,b forms for", target, totals)
        if target == "histogram":
            assert all(totals[m] == 0 for m in range(6, 12)) and totals[12] == 3840
        else:
            assert totals[6] == totals[7] == totals[8] == totals[10] == 0 and totals[9] == 6


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    assert len(list(words())) == 377
    carry_checks()
    histogram_checks()
