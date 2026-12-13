"""Exact checks of the eight path records and the two maps out of the 48-flag torus."""
from collections import Counter, deque
from itertools import combinations, permutations, product


def path_presentations():
    pairs = list(combinations(range(4), 2))
    free = [(0, 2), (0, 3), (1, 3)]
    counts = Counter()
    for bits in product(range(2), repeat=3):
        reversed_pairs = {pair for bit, pair in zip(bits, free) if bit}
        arcs = {(j, i) if (i, j) in reversed_pairs else (i, j) for i, j in pairs}
        scores = tuple(sorted(sum(v == i for i, j in arcs) for v in range(4)))
        counts[scores] += 1
    assert sorted(counts.values()) == [1, 1, 1, 5]
    strong = {(3, 0) if (i, j) == (0, 3) else (i, j) for i, j in pairs}
    paths = {w for w in permutations(range(4)) if all(p in strong for p in zip(w, w[1:]))}
    converse = {w: tuple(3 - v for v in reversed(w)) for w in paths}
    bypass = tuple(range(4))
    fixed = [w for w in paths if converse[w] == w and w != bypass]
    assert len(fixed) == 2
    repairs = []
    for a, b in combinations(paths - {bypass}, 2):
        f = {w: {a: b, b: a}.get(converse[w], converse[w]) for w in paths}
        if all(f[f[w]] == w for w in paths) and sum(f[w] == w for w in paths) == 1:
            repairs.append({a, b})
    assert repairs == [set(fixed)]


directions = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def neighbor(v, i):
    a, b = directions[i % 6]
    return (v[0] + a) % 2, (v[1] + b) % 2


def torus_neighbors(flag):
    v, i, j = flag
    return ((neighbor(v, i), (i + 3) % 6, -j), (v, (i + j) % 6, -j), (v, i, -j))


def cube_neighbors(flag):
    vertex, (a, b, c) = flag
    return ((vertex ^ (1 << a), (a, b, c)), (vertex, (b, a, c)), (vertex, (a, c, b)))


def geometry():
    flags = {(v, i, j) for v in product(range(2), repeat=2)
             for i in range(6) for j in (-1, 1)}
    vertices = set(product(range(2), repeat=2))

    def tetra(flag):
        v, i, j = flag
        w, z = neighbor(v, i), neighbor(v, i + j)
        last, = vertices - {v, w, z}
        return v, w, z, last

    assert set(Counter(map(tetra, flags)).values()) == {2}
    for flag in flags:
        v, w, z, s = tetra(flag)
        assert tuple(map(tetra, torus_neighbors(flag))) == (
            (w, v, z, s), (v, z, w, s), (v, w, s, z))
    start = ((0, 0), 0, 1)
    images = {start: (0, (0, 1, 2))}
    queue = deque([start])
    while queue:
        a = queue.popleft()
        f0, f1, f2 = cube_neighbors(images[a])
        twist = (f2, f1, cube_neighbors(f0)[2])
        for b, target in zip(torus_neighbors(a), twist):
            if b in images:
                assert images[b] == target
            else:
                images[b] = target
                queue.append(b)
    assert set(images) == flags and len(set(images.values())) == 48
    for r, s, expected in [(3, 6, [2, 1, 0]), (6, 3, [2, 1, 0]), (4, 4, [0, 0, 0])]:
        table = []
        for values in [(3, 3, 4), (3, 4, 6), (3, 5, 10)]:
            table.append(sum(r % values[i] == s % values[j] == 0
                             for i, j in permutations(range(3), 2)))
        assert table == expected


if __name__ == '__main__':
    path_presentations()
    geometry()
    print('Eight path records, unique two-record correction, flag quotient table,')
    print('branched 48-to-24 tetrahedral flags, and twisted 48-to-48 cubic flags verified.')
