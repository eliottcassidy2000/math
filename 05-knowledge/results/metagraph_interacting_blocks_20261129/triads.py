#!/usr/bin/env python3
"""Exact coloured clique census from the merged antipodal-line ledgers."""
import csv
import gzip
import json
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path


RESULTS = Path(__file__).resolve().parents[1]
LEDGER = RESULTS / "session67_metagraph_enumeration_information_20261026/session67-root/output"
EXPLORER = RESULTS / "merged_metagraph_black_quotient_bridges_20261020"
ZERO = (0, 0)


def read_order(n):
    """Return merged tiling masses, blue/paired-black multiplicities and blue degrees."""
    mass, degree = Counter(), Counter()
    with (LEDGER / f"nodes_{n}.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            mass[int(row["merged_representative"])] += int(row["tilings_tc"])
    edges = {}
    path = LEDGER / f"lines_{n}.tsv"
    stream = path.open() if path.exists() else gzip.open(str(path) + ".gz", "rt")
    with stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            u, v = int(row["u"]), int(row["v"])
            blue, multiplicity = int(row["blue"]), int(row["multiplicity"])
            b, q = edges.get((u, v), ZERO)
            if blue:
                b = multiplicity
                degree[u] += b
                degree[v] += b
            else:
                if multiplicity % 2:
                    raise ValueError("unpaired black line")
                q = multiplicity // 2
            edges[u, v] = b, q
    return mass, edges, degree


def triangles(adj):
    for u, neighbors in adj.items():
        for v in neighbors:
            if u < v:
                for w in neighbors & adj[v]:
                    if v < w:
                        yield u, v, w


def maximal_cliques(adj, current, candidates, excluded):
    """Bron-Kerbosch with pivoting, over one pair of loop and edge weights."""
    if not (candidates or excluded):
        yield tuple(sorted(current))
        return
    pivot = max(candidates | excluded, key=lambda u: len(candidates & adj[u]))
    for v in sorted(candidates - adj[pivot]):
        yield from maximal_cliques(adj, current + [v], candidates & adj[v], excluded & adj[v])
        candidates.remove(v)
        excluded.add(v)


def support_triangle_count(forward):
    """For i<j<k count k in the intersection of the forward sets of i and j."""
    total = 0
    for neighbors in forward.values():
        remaining = neighbors
        while remaining:
            bit = remaining & -remaining
            remaining -= bit
            j = bit.bit_length() - 1
            total += (neighbors & forward.get(j, 0)).bit_count()
    return total


def all_node_totals(mass, edges, loops):
    dense_id = {u: i for i, u in enumerate(sorted(mass))}
    support = defaultdict(int)
    by_color = defaultdict(lambda: defaultdict(int))
    by_mass_color = defaultdict(lambda: defaultdict(int))
    for (u, v), color in edges.items():
        if u == v:
            continue
        i, target = dense_id[u], 1 << dense_id[v]
        support[i] |= target
        if loops[u] == loops[v]:
            by_color[loops[u], color][i] |= target
            if mass[u] == mass[v]:
                by_mass_color[loops[u], color, mass[u]][i] |= target
    return (support_triangle_count(support),
            sum(support_triangle_count(a) for a in by_color.values()),
            sum(support_triangle_count(a) for a in by_mass_color.values()))


def summary(n):
    mass, edges, degree = read_order(n)
    mixed = {u for u in mass if 0 < degree[u] < mass[u]}
    loops = {u: edges.get((u, u), ZERO) for u in mass}
    black_core = {u: set() for u in mass if loops[u][1]}
    mixed_graph = {u: set() for u in mixed}
    # An S_k action on the induced coloured incidence table has a constant diagonal
    # and a constant off-diagonal. Each eligible clique belongs to one weight bucket.
    buckets = defaultdict(lambda: defaultdict(set))
    for (u, v), edge in edges.items():
        if u == v:
            continue
        if u in mixed and v in mixed:
            mixed_graph[u].add(v)
            mixed_graph[v].add(u)
        if u in black_core and v in black_core and edge[1]:
            black_core[u].add(v)
            black_core[v].add(u)
            if loops[u] == loops[v]:
                adj = buckets[loops[u], edge]
                adj[u].add(v)
                adj[v].add(u)
    black_triangles = sum(1 for _ in triangles(black_core))
    symmetric_black = []
    clique_orders = Counter()
    for adj in buckets.values():
        symmetric_black.extend(triangles(adj))
        for clique in maximal_cliques(adj, [], set(adj), set()):
            clique_orders[len(clique)] += 1

    stats = Counter()
    symmetric_mixed = []
    for tri in triangles(mixed_graph):
        weights = [edges[u, v] for u, v in combinations(tri, 2)]
        diagonals = [loops[u] for u in tri]
        stats["combined"] += 1
        stats["blue"] += all(b for b, q in weights)
        stats["black"] += all(q for b, q in weights)
        stats["black_looped"] += all(q for b, q in weights + diagonals)
        if len(set(weights)) == len(set(diagonals)) == 1:
            symmetric_mixed.append(tri)
            stats["symmetric"] += 1
            stats["symmetric_bicoloured"] += all(weights[0])
    print(f"n={n}: black-loop nodes={len(black_core)}, support triangles={black_triangles}, "
          f"symmetric triangles={len(symmetric_black)}, maximal uniform cliques={dict(sorted(clique_orders.items()))}")
    print("  all-node support / symmetric / symmetric equal-mass:", all_node_totals(mass, edges, loops))
    print(f"  {len(mixed)} mixed nodes; mixed triangle counts {dict(stats)}")
    if n == 7:
        for group in ((62, 166, 620), (90, 298, 624)):
            if len({mass[u] for u in group}) != 1 or any(loops[u] != ZERO for u in group):
                raise ValueError("equal-mass witness")
            if not all(edges[pair] == (0, 1) for pair in combinations(group, 2)):
                raise ValueError("equal-mass witness sides")
            outside = [sum(v not in group and tuple(sorted((u, v))) in edges for v in mass)
                       for u in group]
            print(f"  equal mass {mass[group[0]]}, masks {group}, distinct outside neighbors {outside}")
    if n == 6:
        return sorted(symmetric_black), sorted(symmetric_mixed)
    if n >= 7:
        # Specific witnesses in the note, anchored to the ledger's mask convention.
        example = (67, 106, 168, 339) if n == 7 else (5413, 7708, 10808, 11833, 11953, 12068)
        if not all(edges[u, v] == (0, 1) for u, v in combinations(example, 2)):
            raise ValueError("example off-diagonal")
        if not all(loops[u] == (0, 1) for u in example):
            raise ValueError("example diagonal")
        print(f"  example {example}, masses {tuple(mass[u] for u in example)}")


def crosswalk_and_cycles(triads):
    n = 6
    data = json.loads((EXPLORER / "census_n6.json").read_text())
    coordinates = [(i, j) for i in range(n) for j in range(i+2, n)]
    mesh = [(n-x, n-y) for x, y in data["tiles"]]

    def node_for(mask):
        explorer_mask = sum((1 - ((mask >> coordinates.index(pair)) & 1)) << k
                            for k, pair in enumerate(mesh))
        return data["nodes"][data["pi"][explorer_mask]]

    for group in triads:
        for tri in group:
            nodes = [node_for(mask) for mask in tri]
            print(f"  {tri} -> ids {tuple(node['node'] for node in nodes)}, "
                  f"explorer masks {tuple(node['representative'] for node in nodes)}, "
                  f"masses {tuple(node['mass'] for node in nodes)}")
    for row in data["classes"]:
        if row["H"] != 29:
            continue
        mask = row["representative"]
        wins = {(i, i+1) for i in range(n-1)}
        for k, (i, j) in enumerate(mesh):
            wins.add((j, i) if mask >> k & 1 else (i, j))
        cycles = {}
        for r in (3, 5):
            cycles[r] = [p for p in permutations(range(n), r) if min(p) == p[0] and
                         all(e in wins for e in zip(p, p[1:] + p[:1]))]
        pairs = sum(set(a).isdisjoint(b) for a, b in combinations(cycles[3], 2))
        incidences = sorted(sum(i in c for c in cycles[3]) for i in range(n))
        print(f"  H=29 class={row['class']} mask={mask} scores={row['scores']} "
              f"c3={len(cycles[3])} c5={len(cycles[5])} q={pairs} triangle incidence={incidences}")


if __name__ == "__main__":
    for order in range(4, 9):
        witnesses = summary(order)
        if order == 6:
            crosswalk_and_cycles(witnesses)
