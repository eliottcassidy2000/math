"""Small exact controls for the deletion hosts and directed transfer formulas."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def lifted(graph, pairs, copies):
    result = {(i, u): {(i, v) for v in graph[u]} for i in range(copies) for u in graph}
    cross = set()
    for i in range(copies):
        for u, v in pairs:
            a, b = (i, u), ((i+1) % copies, v)
            result[a].add(b)
            result[b].add(a)
            cross.add((a, b))
    return result, cross


def test_host(graph, pairs):
    d = len(next(iter(graph.values())))
    root = next(iter(graph))
    heads = list(graph[root])
    leaves = [graph[v] - {root} for v in heads]
    anchor = sorted(leaves[0])
    coordinates = {a: (0, i) for i, a in enumerate(anchor)}
    for j in range(1, d):
        for i, a in enumerate(anchor):
            target, = graph[a] & leaves[j]
            coordinates[target] = (j, i)
    assert len(coordinates) == d*(d-1)
    for x, (branch, label) in coordinates.items():
        for y in graph[x]:
            if y in heads:
                assert y == heads[branch]
            else:
                c, b = coordinates[y]
                assert c != branch and ((label == b) == (0 in (c, branch)))
    extension, _ = lifted(graph, pairs, 3)
    assert all(len(nbrs) == d+1 for nbrs in extension.values())
    for x, y in combinations(extension, 2):
        assert len(extension[x] & extension[y]) <= int(y not in extension[x])
    print(f"d={d}: spare-branch host {d*(d+1)+1}, three layers {len(extension)}")


def petersen_controls(graph):
    vertices = list(graph)
    census = Counter()
    for mask in range(1 << len(graph)):
        subset = {v for i, v in enumerate(vertices) if mask >> i & 1}
        if all(v in graph[u] or graph[u] & graph[v] & subset for u, v in combinations(subset, 2)):
            census[len(subset)] += 1
    assert census == {0: 1, 1: 10, 2: 15, 3: 30, 4: 10, 5: 12, 10: 1}
    print("Petersen closed sets by size", sorted(census.items()))

    # F_16 realizes the same even-relation-free labels on these ten points.
    def multiply(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            a <<= 1
            if a & 16:
                a ^= 19
            b >>= 1
        return c
    def label(x):
        square = multiply(x, x)
        return x | multiply(square, x) << 4 | multiply(multiply(square, square), x) << 8
    labels = {v: label(i) for i,v in enumerate(vertices)}
    generators = {labels[v] ^ labels[w] for v in graph for w in graph[v]}
    assert len(generators) == 15
    assert all((a ^ b) not in generators for a, b in combinations(generators, 2))
    assert all(((labels[v] ^ labels[w]) in generators) == (w in graph[v])
               for v, w in combinations(vertices, 2))


def transfer_control():
    n, s = 6, 3
    graph = {v: {(v+1) % n, (v-1) % n} for v in range(n)}
    pairs = [(0, 1), (2, 3), (4, 5)]
    layered, cross = lifted(graph, pairs, s)

    def paths(adj, start):
        def extend(path, used):
            if len(path) == len(adj):
                yield path
                return
            for nxt in adj[path[-1]] - used:
                yield from extend(path+[nxt], used | {nxt})
        yield from extend([start], {start})

    totals = set()
    for mask in range(1 << n):
        adj = {v: set() for v in graph}
        for i in graph:
            u, v = i, (i+1) % n
            if mask >> i & 1:
                u, v = v, u
            adj[u].add(v)
        augmented = {a: {(a[0], w) for w in adj[a[1]]} for a in layered}
        for a,b in cross:
            augmented[a].add(b)
        endpoints = Counter((v, p[-1]) for v in adj for p in paths(adj,v))
        m = [[endpoints[v,u] for u,_ in pairs] for _,v in pairs]
        f = [sum(endpoints[v,u] for v in adj) for u,_ in pairs]
        g = [sum(endpoints[v,u] for u in adj) for _,v in pairs]
        cases = range(len(pairs))
        tr = sum(m[i][j]*m[j][k]*m[k][i] for i,j,k in product(cases, repeat=3))
        open_count = 3*sum(f[i]*m[i][j]*g[j] for i,j in product(cases, repeat=2))
        observed_cycles = observed_paths = 0
        for a in augmented:
            for path in paths(augmented,a):
                jumps = sum(edge in cross for edge in zip(path, path[1:]))
                observed_paths += jumps == s-1
                if a == (0,0) and a in augmented[path[-1]]:
                    observed_cycles += jumps + ((path[-1],a) in cross) == s
        assert (tr,open_count) == (observed_cycles,observed_paths)
        totals.add((tr,open_count))
    assert (3,9) in totals
    print("All 64 directed C6 controls, (cycles, paths)", sorted(totals))


if __name__ == "__main__":
    petersen = {(i,t): {((i+d) % 5,t) for d in ((1,-1) if not t else (2,-2))} | {(i,1-t)}
                for i,t in product(range(5),range(2))}
    test_host(petersen, [((i,0),(i,1)) for i in range(5)])
    petersen_controls(petersen)
    source = HERE.parent/"berggren_sixth_moore_deletions_20261202"/"construction_check.py"
    adjacent = run_path(str(source))["classical_adjacency"]
    vertices = list(product(range(2), range(5), range(5)))
    hs = {v: {w for w in vertices if adjacent(v,w)} for v in vertices}
    test_host(hs, [((0,i,x),(1,i,(x+i*i) % 5)) for i,x in product(range(5),repeat=2)])
    transfer_control()
