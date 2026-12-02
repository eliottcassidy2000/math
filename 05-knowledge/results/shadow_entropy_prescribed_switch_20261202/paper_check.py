"""Finite groupoid controls for PAPER.md. All counts below are exact integers."""
from collections import Counter
from itertools import combinations, permutations
from math import comb, factorial


def beats(i, j):
    if i // 3 == j // 3:
        return (j - i) % 3 == 1
    return i // 3 < j // 3


def independent_polynomial(t):
    """Track touched triangle blocks by mask, retaining both mark degrees."""
    n = 3 * t
    candidates = [(1 << (i // 3), 1, 0) for i in range(n)]
    candidates.extend(((1 << (i // 3)) | (1 << (j // 3)), 0, 1)
                      for i, j in combinations(range(n), 2))
    counts = Counter({(0, 0, 0): 1})
    for mask, dv, de in candidates:
        added = Counter()
        for (used, v, e), count in counts.items():
            added[used | mask, v + dv, e + de] += count
        counts.update(added)
    full = (1 << t) - 1
    return {(v, e): value for (mask, v, e), value in counts.items() if mask == full}


def check_polynomial(t):
    literal = independent_polynomial(t)
    n = 3 * t
    for v in range(n + 1):
        for e in range(comb(n, 2) + 1):
            formula = sum((-1)**(t-j) * comb(t, j) * comb(3*j, v) * comb(comb(3*j, 2), e)
                          for j in range(t + 1))
            assert formula == literal.get((v, e), 0)
    arc_min = min(e for (v, e) in literal if v == 0)
    vertex_min = min(v for (v, e) in literal if e == 0)
    assert (arc_min, vertex_min) == ((t + 1) // 2, t)
    print(f"{t} triangles: min prescribed arcs {arc_min}, min vertices {vertex_min}")


def check_switches(t):
    n = 3*t
    vertices = range(n)
    pairs = list(combinations(vertices, 2))
    words = list(permutations(vertices))
    group = [g for g in words if all(beats(g[i], g[j]) == beats(i, j) for i, j in pairs)]
    assert len(group) == 3**t
    for a, b in pairs:
        residual = [g for g in group if g[a] == a and g[b] == b]
        assert len(residual) == 3**(t - len({a//3, b//3}))

        def arc(i, j):
            return beats(i, j) != ({i, j} == {a, b})

        paths = [w for w in words if all(arc(i, j) for i, j in zip(w, w[1:]))]
        cycles = []
        for length in range(3, n + 1, 2):
            for w in permutations(vertices, length):
                if w[0] == min(w) and all(arc(i, j) for i, j in zip(w, w[1:] + w[:1])):
                    cycles.append(set(w))
        # At these orders a packing contains at most two cycles.
        packings = 1 + 2 * len(cycles) + 4 * sum(
            c.isdisjoint(d) for c, d in combinations(cycles, 2))
        assert len(paths) == packings
        assert all(all(any(g[i] != i for i in w) for w in paths)
                   for g in residual if g != tuple(vertices))
    print(f"{n} vertices: all {len(pairs)} one-arc prescriptions checked")


if __name__ == "__main__":
    for t in (1, 2, 3, 4):
        check_polynomial(t)
    for t in (1, 2):
        check_switches(t)
    assert factorial(3) // 3 == 2
