"""Residual site coloring and the exact binary test on the last two sheets."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import sys

from deck2_grammar import build
from planted_stars import HERE, orbit_chart
from three_stars import A, B, routes


def residual(q, chart, centers, source, stars):
    """Return allowed source sheets per residual slot, and the all-different sets."""
    sheets = set(range(q))
    outside = sorted(set(range(q + 1)) - set(centers) - {source})
    filled = {x: dict(targets) for (b, x), targets in stars.items() if b == source}
    missing = sheets - filled.keys()
    destinations = {}
    allowed = {}
    groups = defaultdict(list)
    for x in missing:
        for c in centers:
            used = {chart[source, c][x]} | {
                chart[k, c][chart[source, k][x]] for k in centers if k != c}
            assert len(used) == len(centers)
            for y in sheets - used:
                destinations.setdefault((c, y), set()).add(x)
    for h in outside:
        free = sheets - {row[h] for row in filled.values()}
        assert len(free) == len(missing)
        for y in free:
            v = (h, y)
            allowed[v] = set(missing)
            groups['branch', h].append(v)
            for c in centers:
                target = (c, chart[h, c][y])
                allowed[v] &= destinations.get(target, set())
                groups['contact', target].append(v)
    for (kind, key), clique in groups.items():
        colors = missing if kind == 'branch' else destinations.get(key, set())
        assert len(clique) == len(colors)
    return sorted(missing), allowed, list(groups.values())


def binary_count(missing, allowed, groups):
    assert len(missing) == 2
    indexed = {x: i for i, x in enumerate(missing)}
    node_lists = {v: {indexed[x] for x in choices} for v, choices in allowed.items()}
    neighbors = {v: set() for v in allowed}
    for clique in groups:
        if len(clique) == 2:
            u, v = clique
            neighbors[u].add(v)
            neighbors[v].add(u)
    unseen = set(allowed)
    answer = 1
    while unseen:
        start = unseen.pop()
        side, stack = {start: 0}, [start]
        flips = {0, 1}
        while stack:
            v = stack.pop()
            flips &= {i ^ side[v] for i in node_lists[v]}
            for w in neighbors[v]:
                if w in side:
                    if side[w] == side[v]:
                        return 0
                else:
                    side[w] = 1 - side[v]
                    unseen.remove(w)
                    stack.append(w)
        answer *= len(flips)
    return answer


def orbit_repair_cost(branch):
    chart, stars = build(HERE / f'deck2_branch{branch}.txt', repair=False)
    occupied = dict(stars[branch, 0])
    signatures = {}
    for h, x in occupied.items():
        y = 1 - x % 2
        p, q = chart[h, A][y], chart[h, B][y]
        signatures[h] = ((y - p) % 56, (y - q) % 56, y % 2, p % 2, q % 2)

    def total(rows):
        values = tuple(sum(signatures[h][i] for h in rows) for i in range(5))
        return (values[0] % 56, values[1] % 56, *values[2:])

    blocked = [{r[1] for r in routes(chart, branch, j)} for j in (56, A, B)]
    goal = (28, 28, *(28 - sum(y % 2 for y in holes) for holes in blocked))
    raw = total(occupied)
    delta = tuple(u - v for u, v in zip(goal, raw))
    counts = []
    for n in (1, 2):
        extras = defaultdict(list)
        for copies in combinations_with_replacement(occupied, n):
            extras[total(copies)].append(copies)
        count = 0
        for omitted in combinations(occupied, n):
            key = tuple(u + v for u, v in zip(total(omitted), delta))
            for copies in extras[(key[0] % 56, key[1] % 56, *key[2:])]:
                count += set(omitted).isdisjoint(copies)
        counts.append(count)
    return (delta[0] % 56, delta[1] % 56), counts


def small_control():
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'moore57_thirteen_20261125'))
    from latin_chart import chart_from_graph, hoffman_edge
    graph = {v: {w for w in range(50) if hoffman_edge(v, w)} for v in range(50)}
    full = chart_from_graph(graph, 0)
    for i in range(6):
        full[6, i] = full[i, 6] = tuple(range(6))
    histogram = Counter()
    for centers in combinations(range(7), 3):
        for b in set(range(7)) - set(centers):
            exterior = sorted(set(range(7)) - set(centers) - {b})
            for a, d in combinations(range(6), 2):
                stars = {(b, x): [(h, full[b, h][x]) for h in exterior]
                         for x in range(6) if x not in (a, d)}
                data = residual(6, full, centers, b, stars)
                count = binary_count(*data)
                brute = 0
                for mask in range(1 << len(exterior)):
                    coloring = {}
                    for bit, h in enumerate(exterior):
                        vals = sorted(v for v in data[1] if v[0] == h)
                        sw = (mask >> bit) & 1
                        coloring[vals[sw]], coloring[vals[1 - sw]] = a, d
                    brute += (all(coloring[v] in opts for v, opts in data[1].items())
                              and all(len({coloring[v] for v in group}) == len(group) for group in data[2]))
                assert count == brute and count >= 1
                histogram[count] += 1
    print("Hoffman–Singleton completions by multiplicity", sorted(histogram.items()))


if __name__ == '__main__':
    m, stars = orbit_chart('period_fourteen_site.txt', 4, ((10, 45, 2), (27, 49, 0)))
    missing, lists, groups = residual(56, m, (56, 0, 28), 1, stars)
    print("Missing sheets, physical slots, cliques", len(missing), len(lists), len(groups))
    print("List size and frequency", sorted(Counter(map(len, lists.values())).items()))
    m, stars = build()
    missing, lists, groups = residual(56, m, (56, 0, 28), 40, stars)
    print("Half branch left", len(missing), len(lists), len(groups))
    print("List size and frequency", sorted(Counter(map(len, lists.values())).items()))
    for b, expected in [(2, ((4, 28), [0, 59])), (40, ((24, 52), [0, 80]))]:
        result = orbit_repair_cost(b)
        assert result == expected
        print("Half-orbit syndrome and one/two-transfer counts", b, result)
    small_control()
