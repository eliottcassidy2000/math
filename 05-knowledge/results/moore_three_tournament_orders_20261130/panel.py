"""Two independently checkable overlays of the same 650-vertex partial Moore packet."""
from collections import Counter
from itertools import combinations
from math import gcd

SIZE = 65
SUPPORTS = ((0, 2, 5, 42, 61), (0, 8, 20, 38, 49), (0, 1, 15, 22, 32))
# Address labels are the lexicographically ordered two-subsets of five points.
# Each triple gives two disjoint labels and an index in SUPPORTS.
CORE_SEAMS = (
    (0, 7, 0), (0, 8, 1), (0, 9, 2), (1, 5, 0), (1, 6, 2), (1, 9, 1),
    (2, 4, 1), (2, 6, 0), (2, 8, 2), (3, 4, 0), (3, 5, 1), (3, 7, 2),
)
EXTRA_SEAMS = ((4, 9), (5, 8), (6, 7))
# The orbit of (x,y) consists of (x+5k,y+5k) for 0 <= k < 13.
CUBIC_ORBITS = (
    (0, 50), (4, 59), (2, 42), (0, 58), (1, 17), (1, 1), (4, 32),
    (2, 13), (3, 29), (2, 60), (3, 41), (3, 11), (0, 38), (1, 9), (4, 5),
)


def site(address, coordinate):
    return SIZE * address + coordinate % SIZE


def add(graph, i, x, j, y):
    u, v = site(i, x), site(j, y)
    assert u != v and v not in graph[u]
    graph[u].add(v)
    graph[v].add(u)


def build_core():
    graph = [set() for _ in range(10 * SIZE)]
    for i in range(10):
        step = 13 if i < 4 else 26
        for x in range(SIZE):
            add(graph, i, x, i, x + step)
    for i, j, color in CORE_SEAMS:
        for x in range(SIZE):
            for offset in SUPPORTS[color]:
                add(graph, i, x, j, x + offset)
    return graph


def build_panel():
    """The uniform affine two-matching overlay with 4,940 edges."""
    graph = build_core()
    for (i, j), second in zip(EXTRA_SEAMS, (2, 2, 11)):
        for x in range(SIZE):
            for offset in (0, second):
                add(graph, i, x, j, 2 * x + offset)
    return graph


def build_cubic_panel():
    """The three-regular seam overlay with 5,135 edges. Index sites by 65*i+x."""
    graph = build_core()
    for (i, j), (left, right) in zip(EXTRA_SEAMS, ((4, 11), (4, 11), (1, 1))):
        for x, y in CUBIC_ORBITS:
            for k in range(13):
                add(graph, i, left * (x + 5 * k), j, right * (y + 5 * k))
    return graph


def norm(difference):
    return min(difference % SIZE, -difference % SIZE)


def difference_set(vertices):
    return {norm(x - y) for x, y in combinations(vertices, 2)}


def affine_screen():
    """Necessary difference conditions for any single-slope union of matchings."""
    unused = [set(range(1, 33)) - {norm(26), norm(52)} for _ in range(10)]
    for i, j, color in CORE_SEAMS:
        holes = difference_set(SUPPORTS[color])
        unused[i].difference_update(holes)
        unused[j].difference_update(holes)
    for i, j in EXTRA_SEAMS:
        assert len(unused[i]) == len(unused[j]) == 10
        solutions = Counter()
        for a in range(1, SIZE):
            if gcd(a, SIZE) != 1 or norm(a * 26) == 26:
                continue
            common = unused[j] & {norm(a * d) for d in unused[i]}
            common -= {norm(a * 26 + 26), norm(a * 26 - 26)}
            # Normalise one offset to zero by a translation of the second cell.
            allowed = [v for v in range(1, SIZE) if norm(v) in common]
            for size in (2, 3):
                for offsets in combinations(allowed, size - 1):
                    distances = difference_set((0, *offsets))
                    if len(distances) == size * (size - 1) // 2 and distances <= common:
                        solutions[size] += 1
        assert solutions == {2: 160}
        print(f'{i},{j}: {solutions[2]} normalized affine pairs and zero triples')


def check(graph, seam_degree):
    labels = list(combinations(range(5), 2))
    petersen = {(i, j) for i, j in combinations(range(10), 2)
                if set(labels[i]).isdisjoint(labels[j])}
    assert {(i, j) for i, j, _ in CORE_SEAMS} | set(EXTRA_SEAMS) == petersen
    for u, neighbors in enumerate(graph):
        i = u // SIZE
        counts = Counter(v // SIZE for v in neighbors)
        assert counts[i] == 2
        for j in range(10):
            if i == j:
                continue
            pair = tuple(sorted((i, j)))
            expected = seam_degree if pair in EXTRA_SEAMS else 5 if pair in petersen else 0
            assert counts[j] == expected
    edges = sum(map(len, graph)) // 2
    assert edges == 4550 + 3 * SIZE * seam_degree
    for u, v in combinations(range(len(graph)), 2):
        assert int(v in graph[u]) + len(graph[u] & graph[v]) <= 1
    # A missing edge can be added at girth >= 5 exactly when its endpoints
    # initially have no common neighbor and no existing path of length three.
    unused = 0
    for i, j in EXTRA_SEAMS:
        for x in range(SIZE):
            u = site(i, x)
            for y in range(SIZE):
                v = site(j, y)
                if v in graph[u]:
                    continue
                unused += 1
                assert graph[u] & graph[v] or any(graph[w] & graph[v] for w in graph[u])
    print(f'{edges} edges, degrees {dict(Counter(map(len, graph)))}, '
          f'{unused} unused seam pairs blocked')


if __name__ == '__main__':
    affine_screen()
    check(build_panel(), 2)
    check(build_cubic_panel(), 3)
