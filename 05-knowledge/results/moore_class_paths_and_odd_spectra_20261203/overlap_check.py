"""Recover erased Moore sites from survivor edges, including a no-private-contact example."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
from random import Random
from runpy import run_path

HERE = Path(__file__).resolve().parent


def recover_one(graph, degree):
    sites = set(graph)
    deficiency = {v: degree - len(graph[v]) for v in sites}
    defect = {v: {w for w in sites - {v} - graph[v]
                  if not graph[v] & graph[w]} for v in sites}
    for v in sites:
        if deficiency[v] == 1:
            return defect[v] | {v}, "private"
    two = {v for v in sites if deficiency[v] == 2}
    line = {v: (defect[v] & two) | {v} for v in two}
    maximum = max(deficiency.values())
    for u, v in combinations(two, 2):
        if v not in line[u]:
            continue
        common = line[u] & line[v]
        # With two incident edges ru,rv there can be one impostor, the edge uv.
        # It meets only those first two edges in the intersection.
        clique = {w for w in common if len(line[w] & common) >= 4}
        if len(clique) <= maximum or len(clique) < 4:
            continue
        assert all(clique <= line[w] for w in clique)
        all_contacts = clique | {s for s in sites-clique if clique <= defect[s]}
        return all_contacts, "line graph"
    raise ValueError("no identifiable footprint")


def replay(original, erased):
    degree = len(next(iter(original.values())))
    erased = set(erased)
    graph = {v: neighbors-erased for v, neighbors in original.items() if v not in erased}
    moves = Counter()
    while erased:
        footprint, method = recover_one(graph, degree)
        # The algorithm can give the new vertex a fresh name. The oracle is used
        # only here to compare the constructed result to the planted graph.
        matches = [v for v in erased if original[v] - erased == footprint]
        assert len(matches) == 1
        v, = matches
        graph[v] = footprint
        for w in footprint:
            graph[w].add(v)
        erased.remove(v)
        moves[method] += 1
    assert graph == original
    return moves


def petersen_obstruction():
    pairs = list(combinations(range(5), 2))
    graph = {u: {v for v in pairs if not set(u)&set(v)} for u in pairs}
    for k in range(1,4):
        for erased in combinations(pairs,k):
            replay(graph,erased)
    remaining = [u for u in pairs if 4 not in u]
    survivors = {u: graph[u] & set(remaining) for u in remaining}
    def preserves(perm):
        f = dict(zip(remaining,perm))
        return all({f[v] for v in row} == survivors[f[u]] for u,row in survivors.items())
    assert sum(preserves(p) for p in permutations(remaining)) == 48
    restrictions = {tuple(tuple(sorted(p[i] for i in u)) for u in remaining)
                    for p in permutations(range(4))}
    assert len(restrictions) == 24


def main():
    petersen_obstruction()
    path = HERE.parent/"berggren_sixth_moore_deletions_20261202"/"construction_check.py"
    adjacent = run_path(str(path))["classical_adjacency"]
    vertices = list(product(range(2), range(5), range(5)))
    graph = {i: {j for j,y in enumerate(vertices) if adjacent(x,y)}
             for i,x in enumerate(vertices)}
    rng = Random(103)
    trials = 0
    for size in range(1,11):
        for trial in range(50):
            replay(graph, rng.sample(list(graph),size))
            trials += 1
    hard = {20,9,41,3,32,26,15,49}
    assert set(len(row & hard) for u,row in graph.items() if u not in hard) == {0,2}
    steps = replay(graph,hard)
    assert steps["line graph"] == 1 and steps["private"] == 7
    u = 0
    v = next(v for v in graph if v != u and v not in graph[u])
    lost = graph[u] ^ graph[v]
    fixed = set(graph) - lost - {u,v}
    assert len(lost) == 12 and all(len(graph[z]&fixed) >= 2 for z in lost)
    assert (graph[u]-lost) == (graph[v]-lost)
    print("Petersen: 175 erasure sets recovered; 48 survivor symmetries versus 24 extendible.")
    print("Hoffman–Singleton:",trials,"seeded recovery trials plus 8-site no-private case",dict(steps))
    print("Nonextendible twin swap after 12 erasures in Hoffman–Singleton.")


if __name__ == "__main__":
    main()
