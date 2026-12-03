"""Finite controls for paired ears, three-edge witnesses and Moore star restoration."""
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

RESULTS = Path(__file__).resolve().parent.parent


def graph_on(labels, adjacent):
    return [{j for j, y in enumerate(labels) if adjacent(x, y)} for x in labels]


def paired_ears(graph, s, t):
    q = len(graph[s]) - 1
    common = graph[s] & graph[t]
    rows = graph[s] - {t} - common
    columns = graph[t] - {s} - common
    assert len(rows) == len(columns) == q
    cells = {}
    matches = {}
    source_paths = [(s, t)] if t in graph[s] else [(s, next(iter(common)), t)]
    ears = []
    for a, b in product(sorted(rows), sorted(columns)):
        if b in graph[a]:
            matches[a] = b
        else:
            x, = graph[a] & graph[b]
            cells[a, b] = x
    assert len(set(cells.values())) == len(cells)
    if t in graph[s]:
        for a, b in zip(sorted(rows), sorted(columns)):
            matches[a] = b
            source_paths.append((s, a, cells[a, b], b, t))
        ears.extend((a, x, b) for (a, b), x in cells.items() if matches[a] != b)
        levels = [{s}, rows, set(cells.values()), columns, {t}]
        expected = 1 + q * q
    else:
        assert len(matches) == len(set(matches.values())) == q
        source_paths.extend((s, a, b, t) for a, b in matches.items())
        ears.extend((a, x, b) for (a, b), x in cells.items())
        c, = common
        symbols = graph[c] - {s, t}
        for z in symbols:
            incident = [(a, b, x) for (a, b), x in cells.items() if x in graph[z]]
            assert {a for a, b, x in incident} == rows
            assert {b for a, b, x in incident} == columns
            ears.append((c, z, incident[0][2]))
        levels = [{s}, rows | {c}, symbols, set(cells.values()), columns, {t}]
        expected = q * (q + 1)
    order = [v for layer in levels for v in sorted(layer)]
    rank = {v: i for i, v in enumerate(order)}
    assert len(rank) == len(graph) == len(order)
    used = {s, t}
    steps = [[] for _ in graph]
    for path in source_paths + ears:
        assert path[0] in used and path[-1] in used
        assert not used.intersection(path[1:-1])
        used.update(path[1:-1])
        for a, b in zip(path, path[1:]):
            assert b in graph[a] and rank[a] < rank[b]
            steps[a].append(b)
    assert len(used) == len(graph)
    counts = [0] * len(graph)
    counts[s] = 1
    for a in order:
        for b in steps[a]:
            counts[b] += counts[a]
    assert counts[t] == expected
    for a in range(len(graph)):
        parents = {u for u in graph[a] if rank[u] < rank[a]}
        children = graph[a] - parents
        assert (not parents) == (a == s)
        assert (not children) == (a == t)
        if a in rows:
            assert parents == {s}


def restore(graph, erased):
    """Use only the current induced graph and the valency to build each footprint.

    Full graph lookups identify and check the newly built vertex in these tests.
    """
    degree = len(graph[0])
    unseen = set(erased)
    known = {i: graph[i] - unseen for i in range(len(graph)) if i not in unseen}
    while unseen:
        unseen_degrees = [len(graph[i] & unseen) for i in unseen]
        deficiencies = [degree - len(row) for row in known.values()]
        assert (sum(b * (b - 1) for b in unseen_degrees) +
                sum(f * (f - 2) for f in deficiencies) ==
                len(unseen) * (len(unseen) - 1 - degree))
        contact = next(x for x, neighbors in known.items() if len(neighbors) == degree - 1)
        footprint = {contact} | {v for v in known if v != contact and v not in known[contact]
                                 and not (known[contact] & known[v])}
        actual, = graph[contact] & unseen
        assert footprint == graph[actual].intersection(known)
        known[actual] = footprint
        for v in footprint:
            known[v].add(actual)
        unseen.remove(actual)
    assert all(known[i] == graph[i] for i in range(len(graph)))


def path_probe_controls(graph, rounds, seed):
    n, degree = len(graph), len(graph[0])
    tools = run_path(str(RESULTS / "moore57_oriented_supergraphs_20261202/reconstruction_check.py"))
    rng = Random(seed)
    tested = 0
    for _ in range(rounds):
        # Give a chosen pair identical exterior tournament directions, so its
        # own bit is invisible even if all the other arcs have been reported.
        first, last = rng.sample(range(n), 2)
        private = (graph[first] ^ graph[last]) - {first, last}
        others = set(range(n)) - private - {first, last}
        order = rng.sample(sorted(others), len(others))
        cut = len(others) // 2
        order[cut:cut] = [first] + rng.sample(sorted(private), len(private)) + [last]
        size = n - rng.choice((0, 1, 2))
        reordered = [{j for j, b in enumerate(order) if b in graph[a]} for a in order]
        table = tools["cyclic_table"](
            [{b for b in row if b < size} for row in reordered[:size]])
        decoded, _, _ = tools["decode"](size, degree, table, propagate_only=True)
        confirmed = [set() for _ in range(size)]
        unresolved = [set() for _ in range(size)]
        for (u, v), truth in decoded.items():
            if truth is not False:
                bucket = confirmed if truth else unresolved
                bucket[u].add(v)
                bucket[v].add(u)
        for u, v in combinations(range(size), 2):
            if v not in unresolved[u] or unresolved[u] != {v} or unresolved[v] != {u}:
                continue
            witness = any(confirmed[x] & confirmed[v] - {u} for x in confirmed[u] - {v})
            assert (not witness) == (v in reordered[u])
            tested += 1
    assert tested > 0
    return tested


if __name__ == "__main__":
    petersen = graph_on(list(combinations(range(5), 2)), lambda a, b: set(a).isdisjoint(b))
    hs_adjacent = run_path(str(RESULTS / "berggren_sixth_moore_deletions_20261202/construction_check.py"))["classical_adjacency"]
    hs = graph_on(list(product(range(2), range(5), range(5))), hs_adjacent)
    for graph in (petersen, hs):
        n, d = len(graph), len(graph[0])
        for s, t in combinations(range(n), 2):
            paired_ears(graph, s, t)
            paired_ears(graph, t, s)
            restore(graph, (s, t))
        rng = Random(57)
        for k in range(1, d + 1):
            cases = combinations(range(n), k) if n == 10 else (rng.sample(range(n), k) for _ in range(60))
            for case in cases:
                restore(graph, case)
        for v in range(n):
            ball = graph[v] | {v}
            restore(graph, ball)
            extra = next(x for x in range(n) if x not in ball)
            restore(graph, ball | {extra})
        print(f"{n} sites: all {n*(n-1)} ordered ear systems and all two-star deletions passed")
    # Degree seven leaves six private length-three routes per nonedge.
    print("Unknown isolated pairs classified from triangle propagation:",
          path_probe_controls(hs, 240, 57))
