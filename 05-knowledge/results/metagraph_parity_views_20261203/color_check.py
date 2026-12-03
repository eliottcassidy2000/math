"""Exact directed color-margin counts, optimal tags and half-rotation witnesses."""
import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial, prod
from pathlib import Path
from runpy import run_path

RESULTS = Path(__file__).resolve().parents[1]
CENSUS = run_path(str(RESULTS / "metagraph_directed_triads_20261129" / "small_census.py"))["census"]


def cover_size(arrows):
    """Construct a bipartite matching and an equal-size vertex cover."""
    graph = defaultdict(set)
    for u, v in arrows:
        graph[u].add(v)
    left, right = {}, {}
    for root in graph:
        if root in left:
            continue
        queue = deque([root])
        reached = {root}
        predecessor = {}
        free = None
        while queue and free is None:
            u = queue.popleft()
            for v in graph[u]:
                if v in predecessor:
                    continue
                predecessor[v] = u
                if v not in right:
                    free = v
                    break
                nxt = right[v]
                if nxt not in reached:
                    reached.add(nxt)
                    queue.append(nxt)
        while free is not None:
            u = predecessor[free]
            previous = left.get(u)
            left[u], right[free] = free, u
            free = previous

    seen_left = set(graph) - left.keys()
    seen_right = set()
    queue = deque(seen_left)
    while queue:
        u = queue.popleft()
        for v in graph[u]:
            if left.get(u) == v or v in seen_right:
                continue
            seen_right.add(v)
            assert v in right
            if right[v] not in seen_left:
                seen_left.add(right[v])
                queue.append(right[v])
    left_cover = set(graph) - seen_left
    assert all(u in left_cover or v in seen_right for u, v in arrows)
    assert len(left_cover) + len(seen_right) == len(left)
    return len(left)


def margins(arrows):
    row, col = Counter(), Counter()
    for (i, j), count in arrows.items():
        row[i] += count
        col[j] += count
    return tuple(sorted(row.values(), reverse=True)), tuple(sorted(col.values(), reverse=True))


def number_of_tables(arrows):
    rows, columns = margins(arrows)
    if min(len(rows), len(columns)) <= 1:
        return 1

    @lru_cache(None)
    def count(i, residual):
        if i == len(rows) - 1:
            return 1
        def choose(j, left, new):
            if j == len(residual):
                return count(i + 1, tuple(sorted(new, reverse=True))) if left == 0 else 0
            return sum(choose(j + 1, left - t, new + [residual[j] - t])
                       for t in range(min(left, residual[j]) + 1))
        return choose(0, rows[i], [])

    return count(0, columns)


def scores(n, free, mask):
    d = list(range(n - 1, -1, -1))
    for k, (i, j) in enumerate(free):
        if mask >> k & 1:
            d[i] -= 1
            d[j] += 1
    return d


def certificate(n):
    h = n // 2
    free = [(i, j) for i, j in combinations(range(n), 2) if i + 1 < j]
    pos = {edge: j for j, edge in enumerate(free)}
    full = (1 << len(free)) - 1
    s = sum(1 << j for j, (a, b) in enumerate(free) if a < h <= b and (a, b) != (0, n-1))
    x = (1 << pos[0, n-2]) | (1 << pos[1, n-1])
    transitive_triangles = lambda mask: sum(d * (d-1) // 2 for d in scores(n, free, mask))
    assert transitive_triangles(x ^ s) - transitive_triangles(x) == n - 4
    assert transitive_triangles(full ^ x ^ s) - transitive_triangles(full ^ x) == 2*n - 10


def main(max_order):
    for n in range(6, 41, 2):
        certificate(n)
    print("Half-rotation triple differences checked at every even order 6 through 40.")
    expected_match = {3:(1,0), 4:(1,1), 5:(6,5), 6:(9,22), 7:(72,216), 8:(162,3085)}
    expected_scored = {3:(1,1), 4:(1,1), 5:(1,4), 6:(600,5868086701579583203457064868663394754895872000000)}
    for n in range(3, max_order + 1):
        nodes, arrows, _ = CENSUS(n)
        cover = tuple(map(cover_size, arrows))
        if n in expected_match:
            assert cover == expected_match[n]
        print(f"n={n} merged nodes={len(nodes)}, optimal tags (blue, black)={cover}", flush=True)
        if n == 7:
            free = [(i, j) for i, j in combinations(range(n), 2) if i + 1 < j]
            parity = {u: (35 - sum(d*(d-1)//2 for d in scores(n, free, u))) % 2 for u in nodes}
            cuts = []
            for p in range(2):
                cells = {(u, v): m for (u, v), m in arrows[0].items() if parity[u] == p}
                assert all(parity[v] != p for _, v in cells)
                cuts.append((len({u for u,_ in cells}), len({v for _,v in cells}), cover_size(cells)))
            assert cuts == [(40, 40, 36), (39, 39, 36)]
            print("  parity parts (open nodes, closed nodes, matching):", cuts)
        if n <= 5:
            tables = tuple(map(number_of_tables, arrows))
            assert tables == ((2892, 11340) if n == 5 else (1, 1))
            print("  tables from plain margins:", tables)
            if n == 5:
                probabilities = []
                for layer in arrows:
                    r, c = margins(layer)
                    favorable = prod(factorial(d) for d in r + c)
                    total = factorial(sum(r)) * prod(factorial(d) for d in layer.values())
                    probabilities.append(Fraction(favorable, total))
                assert probabilities == [Fraction(1, 2520), Fraction(4, 10395)]
                assert prod(probabilities) == Fraction(1, 6548850)
                print("  exact native-matrix probability under uniform slot pairing:", prod(probabilities))
        if n <= 6:
            free = [(i, j) for i, j in combinations(range(n), 2) if i + 1 < j]
            profile = {}
            for u in nodes:
                d = scores(n, free, u)
                profile[u] = min(tuple(sorted(d)), tuple(sorted(n - 1 - v for v in d)))
            output = []
            for layer in arrows:
                blocks = defaultdict(dict)
                for (u, v), multiplicity in layer.items():
                    blocks[profile[u], profile[v]][u, v] = multiplicity
                ways = 1
                for block in blocks.values():
                    ways *= number_of_tables(block)
                output.append(ways)
            assert tuple(output) == expected_scored[n]
            print("  tables from score-profile-resolved margins:", tuple(output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-order", type=int, default=7, choices=range(3, 9))
    main(parser.parse_args().max_order)
