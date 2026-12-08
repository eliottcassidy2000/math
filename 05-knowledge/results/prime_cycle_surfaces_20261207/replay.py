"""Exact finite examples for the prime-cycle synthesis. Requires python-flint."""

from collections import Counter
from itertools import combinations, product
from math import comb, gcd

from flint import fmpz_mat


def determinant(v, w):
    return v[0] * w[1] - v[1] * w[0]


def fork_counts(p):
    squares = {x * x % p for x in range(1, p)}
    totals = Counter()
    for m, n in [(t, 1) for t in range(p)] + [(1, 0)]:
        children = [(2 * m - n, m), (2 * m + n, m), (m + 2 * n, n)]
        dets = [determinant(v, w) % p for v, w in combinations(children, 2)]
        value = m * n * (m**4 - n**4) % p
        assert dets[0] * dets[1] * dets[2] % p == -2 * value % p
        assert dets.count(0) == int(value == 0)
        totals["branch" if not value else "split" if value in squares else "nonsplit"] += 1
    return tuple(totals[key] for key in ("branch", "split", "nonsplit"))


def check_composite_forks():
    # Count every primitive column, then divide by the free unit scaling action.
    for modulus, expected in [(25, (6, 6)), (65, (36, 12))]:
        roots = collisions = 0
        units = sum(gcd(t, modulus) == 1 for t in range(modulus))
        for m, n in product(range(modulus), repeat=2):
            if gcd(m, n, modulus) != 1:
                continue
            children = [(2*m-n, m), (2*m+n, m), (m+2*n, n)]
            roots += m*n*(m**4-n**4) % modulus == 0
            collisions += any(determinant(a, b) % modulus == 0 for a, b in combinations(children, 2))
        assert (roots, collisions) == (expected[0] * units, expected[1] * units)
    p, q = 641, 6700417
    m = p * pow(p, -1, q)
    assert m % p == 0 and m % q == 1 and p*q == 2**32+1
    assert m*(m**4-1) % (p*q) == 0
    assert all(v % (p*q) for v in (-2*m, -(m*m+1), 1-m*m))


def check_farey(p):
    def canonical(v):
        return min(v, tuple(-x % p for x in v))

    def slope(v):
        a, b = v
        return a * pow(b, -1, p) % p if b else p

    vertices = sorted({canonical(v) for v in product(range(p), repeat=2) if any(v)})
    adj = {v: set() for v in vertices}
    for v, w in combinations(vertices, 2):
        if determinant(v, w) % p in {1, p - 1}:
            adj[v].add(w)
            adj[w].add(v)
    faces = set()
    root_links = Counter()
    for v, neighbors in adj.items():
        assert len(neighbors) == len({slope(w) for w in neighbors}) == p
        corners = set()
        for w, u in combinations(neighbors, 2):
            if u in adj[w]:
                faces.add(tuple(sorted((v, w, u))))
                corners.add(tuple(sorted((slope(w), slope(u)))))
        assert len(corners) == p
        if slope(v) == p:
            root_links[frozenset(corners)] += 1
    root = vertices[0]
    antistar_faces = [f for f in faces if root not in f]
    antistar_edges = {e for f in antistar_faces for e in combinations(f, 2)}
    counts = (1, len(vertices) - 1, len(antistar_edges), len(antistar_faces))

    def height(n):
        return sum(count * comb(n - 1, j) for j, count in enumerate(counts) if j < n)

    chi = len(vertices) - sum(map(len, adj.values())) // 2 + len(faces)
    assert 4 * height(1) - 6 * height(2) + 4 * height(3) - height(4) == 2 - chi
    for t in (1, 2, 7):
        before = (2*t, 3*t+6, 5*t+5)
        after = (2*t+5, 3*t+1, 5*t+6)
        assert sum(map(height, after)) - sum(map(height, before)) == chi - 1
    assert (len(root_links), chi, height(3)) == {
        3: (1, 2, 10), 5: (1, 2, 48), 17: (4, -264, 1494)
    }[p]
    if p == 5:
        projected = {frozenset(map(slope, f)) for f in faces}
        assert len(projected) == 10
        reduced = [f for f in projected if 5 not in f]
        reduced_edges = {frozenset(e) for f in reduced for e in combinations(f, 2)}
        assert (len(reduced_edges), len(reduced)) == (10, 5)
        def quotient_height(n):
            return sum(size * comb(n-1, j) for j, size in enumerate((1, 5, 10, 5)) if j < n)
        assert quotient_height(3) == 21
        assert sum(map(quotient_height, (2, 9, 10))) == sum(map(quotient_height, (7, 4, 11)))
        all_colors = set(range(5))
        def color(edge):
            u, v = sorted(edge)
            return u if v == 5 else 3 * (u + v) % 5
        labels = {f: frozenset(all_colors - {color(e) for e in combinations(f, 2)})
                  for f in projected}
        assert len(set(labels.values())) == 10
        for f, g in combinations(projected, 2):
            assert (len(f & g) == 2) == labels[f].isdisjoint(labels[g])
    return len(vertices), len(faces), len(root_links), chi


def check_petersen():
    labels = list(map(frozenset, combinations(range(5), 2)))
    adj = {i: {j for j in range(10) if a.isdisjoint(labels[j])} for i, a in enumerate(labels)}
    pentagons = [set(s) for s in combinations(range(10), 5)
                 if all(len(adj[i].intersection(s)) == 2 for i in s)]
    assert len(pentagons) == 12
    corners = [(i, j, k) for i in adj for j, k in combinations(sorted(adj[i]), 2)]
    coverage = [tuple(h for h, f in enumerate(pentagons) if set(corner) <= f)
                for corner in corners]
    assert all(len(pair) == 2 for pair in coverage)
    defects = Counter()
    for chosen in combinations(range(12), 6):
        marked = set(chosen)
        defects[sum(len(marked.intersection(pair)) != 1 for pair in coverage)] += 1
    assert defects[0] == 2 and min(k for k in defects if k) == 8
    return dict(sorted(defects.items()))


def cyclic_matrix(d):
    # Multiplication by t on Z[t]/(1+t+...+t^(d-1)).
    return fmpz_mat([[int(i == j + 1) if j < d-2 else -1
                      for j in range(d-1)] for i in range(d-1)])


def kronecker(a, b):
    return fmpz_mat([[a[i, j] * b[k, ell] for j in range(a.ncols()) for ell in range(b.ncols())]
                     for i in range(a.nrows()) for k in range(b.nrows())])


def norm_smith(h, m):
    identity = fmpz_mat([[int(i == j) for j in range(h.nrows())] for i in range(h.nrows())])
    power = identity
    norm = fmpz_mat(h.nrows(), h.ncols())
    for _ in range(m):
        norm += power
        power = power * h
    assert power == identity
    smith = norm.snf()
    return [int(smith[i, i]) for i in range(h.nrows()) if smith[i, i]]


def check_homology():
    h = kronecker(cyclic_matrix(2), cyclic_matrix(3))
    for m, expected in [(6, []), (18, [3]*2), (36, [2]*8)]:
        diagonal = norm_smith(h, m)
        assert diagonal == expected
        print(f"Adjoining {m}: free rank {h.nrows()-len(diagonal)}, Smith entries {diagonal}")
        if m < 36:
            h = kronecker(h, cyclic_matrix(m))


def check_shelves():
    def shelf(d):
        values = []
        j = 0
        while (value := comb(j + d - 1, d)) <= 117:
            values.append(value)
            j += 1
        return values
    base = {sum(terms) for terms in product(*(shelf(d) for d in (2, 3, 6)))}
    assert set(range(61)) <= base and {61, 117}.isdisjoint(base)
    assert 56 == shelf(18)[2] + shelf(36)[2] and 115 in base and 5 in base


def check_mirror():
    # A half-word has four bits. Its mirror reverses and complements them.
    def rc(n):
        return 15 ^ int(f"{n:04b}"[::-1], 2)
    chords = set()
    for x in range(256):
        a, b = x >> 4, rc(x & 15)
        mirror = (b << 4) | rc(a)
        if x <= mirror:
            low, high = sorted((a, b))
            chords.add((low, high + 2))
    assert chords == {(i, j) for i, j in combinations(range(18), 2) if j-i > 1}
    assert (len(chords), 1 + 2**16) == (136, 65537)


if __name__ == "__main__":
    expected_forks = {
        3:(4,0,0), 5:(6,0,0), 7:(4,2,2), 13:(6,4,4), 17:(6,12,0),
        19:(4,8,8), 37:(6,16,16), 59:(4,28,28), 61:(6,28,28), 257:(6,156,96),
    }
    for prime, expected in expected_forks.items():
        assert fork_counts(prime) == expected
    check_composite_forks()
    for prime in (3, 5, 17):
        print(f"Farey {prime}: vertices, faces, projected links per root, Euler =", check_farey(prime))
    print("Six-face subsets of Petersen, by defective corners:", check_petersen())
    check_shelves()
    check_mirror()
    check_homology()
    print("All exact checks passed.")
