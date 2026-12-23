"""Exact checks for the reading notes. Standard library, no downloaded data."""

from collections import Counter
from itertools import combinations, permutations, product


def check(value):
    if not value:
        raise ArithmeticError("failed exact check")


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def two_figures():
    squares = set(product(range(5), repeat=2))

    def adj(p, q):
        return p != q and (p[0] == q[0] or p[1] == q[1])

    v = (0, 0)
    near = {p for p in squares if adj(p, v)}
    far = squares - near - {v}
    coords = {frozenset(p for p in near if adj(p, q)) for q in far}
    check(len(near) == 8 and len(coords) == len(far) == 16)
    check(all(len(c) == 2 for c in coords))

    forms = range(8, 16)
    check(all(rank(t) == 3 for t in combinations(forms, 3)))
    sizes = Counter(rank(t) for t in combinations(forms, 4))
    check(sizes == {3: 14, 4: 56})
    check(all(sum(rank((*t, x)) == 3 for x in forms if x not in t) == 1
              for t in combinations(forms, 3)))
    # Row forms have high bit one. After a basis image is chosen, each
    # additional independent fixed form cuts the linear stabilizer accordingly.
    gl = [g for g in permutations(range(1, 16), 4) if rank(g) == 4]
    fixed_counts = []
    for u in range(5):
        fixed_counts.append(len(gl))
        if u != 4:
            x = u + 8
            gl = [g for g in gl if (g[3] ^ (g[0] if x & 1 else 0) ^
                                    (g[1] if x & 2 else 0)) == x]
    check(fixed_counts == [20160, 1344, 96, 8, 8])
    print("rook coordinates", len(coords), "ranks", sizes, "stabilizers", fixed_counts)


def tournament(a):
    return (all(not r[i] for i, r in enumerate(a)) and
            all(a[i][j] + a[j][i] == 1 for i, j in combinations(range(len(a)), 2)))


def permute(a, rows, cols):
    return tuple(tuple(a[i][j] for j in cols) for i in rows)


def boards():
    v = tuple(range(5))
    group = list(permutations(v))
    affine = {tuple((c*i+d) % 5 for i in v) for c in range(1, 5) for d in v}
    masks = list(combinations(v, 2))
    counts, marked, labelled, types = Counter(), Counter(), Counter(), {}
    for m in range(1024):
        a = [[0]*5 for _ in v]
        for s, (i, j) in enumerate(masks):
            a[i][j] = (m >> s) & 1
            a[j][i] = 1 - a[i][j]
        a = tuple(map(tuple, a))
        r = rank(sum(x << i for i, x in enumerate(row)) for row in a)
        labelled[r] += 1
        orbit = {permute(a, p, p) for p in group}
        types[min(orbit)] = (r, len(orbit) != 120)
        aff = {permute(a, p, p) for p in affine}
        transports = []
        for p in group:
            b = permute(a, v, p)
            if not tournament(b):
                continue
            support = sum(i != p[i] for i in v)
            counts[support] += 1
            if support:
                transports.append(p)
                check(permute(a, p, p) == a)
                if support == 5:
                    # The square advances on the once-triangular pentagon.
                    for i in v:
                        j = p[p[i]]
                        check(a[i][j] and sum(a[j][k]*a[k][i] for k in v) == 1)
            check(b in orbit)
            if p in affine:
                marked[support] += 1
                check(b in aff)
        check(len(transports) == int(len(orbit) < 120))
    check(counts == {0: 1024, 3: 160, 5: 24})
    check(marked == {0: 1024, 5: 4})
    check(Counter(r for r, _ in types.values()) == {3: 1, 4: 7, 5: 4})
    print("relative tournament hits", counts, "affine", marked)
    print("labelled ranks", labelled, "types by (rank, symmetric)", Counter(types.values()))


def reflection_test():
    for d in (3, 5, 7):
        failures = sum(not any(all(w[t] == w[(c-t) % d] for t in range(d))
                               for c in range(d)) for w in product(range(2), repeat=d))
        check(failures == {3: 0, 5: 0, 7: 28}[d])
    # Independent check of the odd three-cycle system.
    check(len({((a+b) % 3, (a+c) % 3, (b+c) % 3)
               for a, b, c in product(range(3), repeat=3)}) == 27)


def four_triangles(twist):
    def bit(i, j):
        a, x = divmod(i, 3)
        b, y = divmod(j, 3)
        if a == b:
            return int((y-x) % 3 == 2)
        if a > b:
            return 1 - bit(j, i)
        return int((x+y) % 3 != (twist if (a, b) == (0, 1) else 0))

    v = tuple(range(12))
    a = tuple(tuple(bit(i, j) for j in v) for i in v)
    b = permute(a, v, [3*(i//3)+(i+1) % 3 for i in v])
    check(tournament(a) and tournament(b))
    # Degrees force each block onto itself. Enumerate even those maps
    # within each block that need not be reflections.
    degrees = [7, 6, 5, 4]
    check(list(map(sum, a)) == list(map(sum, b)) == [d for d in degrees for _ in range(3)])
    hits = 0
    for maps in product(permutations(range(3)), repeat=4):
        p = [3*i+x for i, m in enumerate(maps) for x in m]
        hits += permute(b, p, p) == a
    check(hits == (1 if twist == 0 else 0))
    return hits


if __name__ == "__main__":
    two_figures()
    boards()
    reflection_test()
    print("degree-compatible isomorphisms, untwisted and twisted",
          [four_triangles(i) for i in range(3)])
