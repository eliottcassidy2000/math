"""Finite oriented-flag gluings for all five unfoldings and A5 intermediate curves."""
from collections import deque
from math import lcm


def perm(n, *cycles):
    image = list(range(n))
    for cycle in cycles:
        for i, x in enumerate(cycle):
            image[x] = cycle[(i + 1) % len(cycle)]
    return tuple(image)


def compose(g, h):
    return tuple(g[i] for i in h)


def power(g, exponent):
    h = tuple(range(len(g)))
    for _ in range(exponent):
        h = compose(h, g)
    return h


def period(g):
    h, identity = g, tuple(range(len(g)))
    n = 1
    while h != identity:
        h, n = compose(h, g), n + 1
    return n


def joint_group(r, s):
    p = period(r)
    ell = lcm(p, 2)
    identity = tuple(range(len(r)))
    generators = ((r, ell // p), (s, ell // 2))
    found = {(identity, 0)}
    queue = deque(found)
    while queue:
        g, k = queue.popleft()
        for h, j in generators:
            next_state = (compose(g, h), (k + j) % ell)
            if next_state not in found:
                found.add(next_state)
                queue.append(next_state)
    return found


def genera(r, s):
    p = period(r)
    ell = lcm(p, 2)
    q = period(compose(r, s))
    states = joint_group(r, s)
    g = {w for w, _ in states}
    deck = {w for w, k in states if k == 0}
    d = len(states) // len(g)
    vertex = power(compose(r, s), ell)
    inertia = period(vertex)
    base_genus = (1 + ell - ell // p - ell // 2) // 2
    doubled_genus = 2 + len(deck) * (2 * base_genus - 2) + len(deck) - len(deck) // inertia
    assert doubled_genus % 2 == 0
    return (p, q, d, len(deck), inertia, base_genus, doubled_genus // 2), g, vertex


def fixed_counts(g, involutions, axes):
    inv = power(g, period(g) - 1)
    def conjugate(x):
        return compose(compose(g, x), inv)
    f5 = sum(i == x for i, x in enumerate(g))
    f6 = sum(frozenset(map(conjugate, a)) == a for a in axes)
    f15 = sum(conjugate(x) == x for x in involutions)
    return f5, f6, f15


def rank_mod(rows, prime):
    a = [[x % prime for x in row] for row in rows]
    rank = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        unit = pow(a[rank][j], -1, prime)
        for i in range(rank + 1, len(a)):
            multiple = a[i][j] * unit
            a[i] = [(x - multiple * y) % prime for x, y in zip(a[i], a[rank])]
        rank += 1
    return rank


def check_correspondences(group, involutions, axes):
    edges = sorted(involutions)
    def fixed_letter(e):
        return next(i for i in range(5) if e[i] == i)
    def conjugate(w, e):
        return compose(compose(w, e), power(w, period(w) - 1))
    e0 = edges[0]
    e1 = next(e for e in edges if fixed_letter(e) == fixed_letter(e0) and e != e0)
    rotation = {conjugate(w, e0): conjugate(w, e1) for w in group}
    assert len(rotation) == 15 and all(rotation[rotation[rotation[e]]] == e for e in edges)
    normalizers = [{w for w in group if {conjugate(w, a) for a in axis} == axis}
                   for axis in axes]
    for i, h in enumerate(normalizers):
        for j, k in enumerate(normalizers):
            assert sum(e in h and e in k for e in edges) == 1 + 4 * (i == j)
            assert sum(e in h and rotation[e] in k for e in edges) == 2 * (i != j)
    def duads(e):
        return {(v, e[v]) for v in range(5) if v < e[v]}
    neighbors = {e: {f for f in edges if e != f and duads(e) & duads(f)} for e in edges}
    for e in edges:
        for h in normalizers:
            assert len(neighbors[e] & h) == 2 * (e not in h)
        for f in edges:
            two_walks = len(neighbors[e] & neighbors[f])
            shared_axes = sum(e in h and f in h for h in normalizers)
            assert two_walks == 4 * (e == f) + (fixed_letter(e) != fixed_letter(f))
            assert shared_axes == two_walks - (f in neighbors[e]) - 2 * (e == f)
    def row(e):
        return [int(e in h) - int(e in normalizers[-1]) for h in normalizers[:-1]]
    matrix = []
    for i in range(5):
        fiber = [e for e in edges if fixed_letter(e) == i]
        matrix.extend(row(e) + row(rotation[e]) for e in fiber[:2])
    assert rank_mod(matrix, 2) == 4 and rank_mod(matrix, 3) == 9


def a5_cards(g, vertex, base_genus, expected):
    involutions = {w for w in g if period(w) == 2}
    axes = {frozenset(power(w, j) for j in range(5)) for w in g if period(w) == 5}
    assert len(involutions) == 15 and len(axes) == 6
    check_correspondences(g, involutions, axes)
    for w in g:
        f5, f6, f15 = fixed_counts(w, involutions, axes)
        assert f15 + 2 == f5 + 2 * f6
    e = period(vertex)
    row = []
    for n, f in zip((5, 6, 15), fixed_counts(vertex, involutions, axes)):
        doubled = 2 + n * (2 * base_genus - 2) + (n - f) * (e - 1) // e
        assert doubled % 2 == 0
        row.append(doubled // 2)
    assert row == expected, row


def main():
    cases = [
        ('tetrahedron', perm(4, (0, 1, 2)), perm(4, (0, 1), (2, 3)), (3, 3, 2, 4, 1, 1, 1)),
        ('octahedron', perm(4, (0, 1, 2)), perm(4, (0, 3)), (3, 4, 3, 12, 2, 1, 4)),
        ('icosahedron', perm(5, (0, 1, 2)), perm(5, (0, 3), (1, 4)), (3, 5, 6, 60, 5, 1, 25)),
        ('cube', perm(4, (0, 1, 2, 3)), perm(4, (0, 1)), (4, 3, 4, 24, 3, 1, 9)),
        ('dodecahedron', perm(5, (0, 1, 2, 3, 4)), perm(5, (0, 1), (2, 3)),
         (5, 3, 10, 60, 3, 2, 81)),
    ]
    for name, r, s, expected in cases:
        row, group, vertex = genera(r, s)
        assert row == expected, (name, row)
        print(name, row)
        if name == 'icosahedron':
            a5_cards(group, vertex, row[-2], [3, 3, 7])
        if name == 'dodecahedron':
            a5_cards(group, vertex, row[-2], [7, 9, 21])


if __name__ == '__main__':
    main()
