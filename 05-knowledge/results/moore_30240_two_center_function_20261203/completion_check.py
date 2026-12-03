"""Decode two deficient centers without an exception-edge or subset-sum search."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
from random import Random
from runpy import run_path

HERE = Path(__file__).resolve().parent


def edge(i, j):
    return (min(i, j), max(i, j))


def rows(n, edges):
    graph = [set() for _ in range(n)]
    for u, v in edges:
        graph[u].add(v)
        graph[v].add(u)
    return graph


def moore(graph, degree):
    return (len(graph) == degree**2+1 and all(len(v)==degree for v in graph) and
            all(len(graph[u] & graph[v]) == int(v not in graph[u])
                for u,v in combinations(range(len(graph)),2)))


def far(graph, sites):
    return {s: {t for t in sites - {s} - graph[s] if not (graph[s] & graph[t])}
            for s in sites}


def decode(n, degree, present, centers):
    """Return all labelled completions of a valid two-center deficit input, d >= 3."""
    u,v = centers
    sites = set(range(n)) - {u,v}
    fixed = {e for e in present if set(e) <= sites}
    graph = rows(n,fixed)
    distant = far(graph,sites)
    reports = {t for s in sites if len(graph[s]) == degree for t in distant[s]}
    if not reports:
        reports = {s for s in sites if len(graph[s]) == degree-1 and len(distant[s]) == degree}
    if reports and len(reports) != 2:
        return set()
    direct = edge(u,v) in present
    if reports:
        leaf_edge = edge(*reports)
        if direct or leaf_edge in fixed:
            return set()
        fixed.add(leaf_edge)
        graph = rows(n,fixed)
        distant = far(graph,sites)
        direct = True
    deficit = {s: degree-len(graph[s]) for s in sites}
    private = {s for s in sites if deficit[s] == 1}
    shared = {s for s in sites if deficit[s] == 2}
    if len(private) != 2*(degree-1) or len(shared) != int(not direct):
        return set()
    if any(d not in (0,1,2) for d in deficit.values()):
        return set()
    first = min(private)
    side_a = {first} | (private & distant[first])
    side_b = private-side_a
    if len(side_a) != degree-1 or any(private & distant[s] != side-{s}
                                       for side in (side_a,side_b) for s in side):
        return set()
    results = set()
    for left, right in ((side_a,side_b), (side_b,side_a)):
        candidate = fixed | {edge(u,s) for s in left | shared} | {edge(v,s) for s in right | shared}
        if direct:
            candidate.add(edge(u,v))
        if present <= candidate and moore(rows(n,candidate),degree):
            results.add(frozenset(candidate))
    return results


def deletion_patterns(edges, centers):
    u,v = centers
    cs = {u,v}
    left = [e for e in edges if u in e and v not in e]
    right = [e for e in edges if v in e and u not in e]
    def subsets(e):
        return (s for k in range(len(e)+1) for s in combinations(e,k))
    for a,b in product(subsets(left),subsets(right)):
        spokes = set(a+b)
        leaves = {i for e in spokes for i in e if i not in cs}
        if len(leaves)!=len(spokes):
            continue
        if a and b:
            yield spokes
        if centers in edges:
            for exc in edges:
                if not set(exc) & (leaves | cs):
                    yield spokes | {centers,exc}


def mask(edges, indices):
    return sum(1 << indices[e] for e in edges)


def checks_petersen():
    all_boards = run_path(str(HERE.parent/"moore_class_paths_and_odd_spectra_20261203"/
                              "arithmetic_check.py"))["petersen_boards"]()
    sites = list(combinations(range(5),2))
    indices = {e:i for i,e in enumerate(combinations(range(10),2))}
    edges = {e for e in indices if not set(sites[e[0]]) & set(sites[e[1]])}
    results = {}
    for centers in [(0,1),(0,7)]:
        tally = Counter()
        for lost in deletion_patterns(edges,centers):
            known = edges-lost
            partial = mask(known,indices)
            goal = {h for h in all_boards if h & partial == partial}
            actual = {mask(h,indices) for h in decode(10,3,known,centers)}
            assert actual == goal
            tally[len(actual)] += 1
        results[centers in edges] = tally
    assert results == {False:{1:30,2:3}, True:{1:102,2:3}}
    total_unique = len(all_boards) * (15*102+30*30)
    total_double = len(all_boards) * (15*3+30*3)//2
    print("Petersen:",len(all_boards),"labelled boards;",total_unique,"unique,",total_double,"double partials")


def checks_hs():
    adjacent = run_path(str(HERE.parent/"berggren_sixth_moore_deletions_20261202"/
                            "construction_check.py"))["classical_adjacency"]
    sites = list(product(range(2),range(5),range(5)))
    edges = {e for e in combinations(range(50),2) if adjacent(sites[e[0]],sites[e[1]])}
    rng = Random(30240)
    samples = Counter()
    for u,v in combinations(range(50),2):
        cs={u,v}
        private_u = [e for e in sorted(edges) if u in e and v not in e and
                     not any(edge(z,v) in edges for z in set(e)-{u})]
        private_v = [e for e in sorted(edges) if v in e and u not in e and
                     not any(edge(z,u) in edges for z in set(e)-{v})]
        private = private_u+private_v
        for k in (1,6):
            lost = set(rng.sample(private_u,k)+rng.sample(private_v,k))
            result=decode(50,7,edges-lost,(u,v))
            assert frozenset(edges) in result and len(result)==(2 if k==6 else 1)
            samples["ordinary"] += 1
        if (u,v) in edges:
            for incident in (False,True):
                neighbors = {x for e in private for x in e}-cs
                exc = next(e for e in sorted(edges) if not set(e)&cs and bool(set(e)&neighbors)==incident)
                lost = {(u,v),exc} | {e for e in private if not set(e) & set(exc)}
                result=decode(50,7,edges-lost,(u,v))
                assert frozenset(edges) in result and len(result)==(1 if incident else 2)
                samples["exceptional"] += 1
    print("Hoffman–Singleton:",dict(samples),"across all 1,225 center pairs")


def boundary_control():
    edges = {e for e in combinations(range(5),2) if e[1]-e[0] in (1,4)}
    known = edges-{(0,1),(1,2),(3,4)}
    boards = {frozenset(edge(p[i],p[j]) for i,j in edges) for p in permutations(range(5))}
    found = {g for g in boards if known <= g}
    cases = {frozenset(e for e in g-known if not set(e)&{0,1}) for g in found}
    assert len(found)==4 and cases=={frozenset(),frozenset({(2,4)}),frozenset({(3,4)})}
    print("C5: four completions across three branches")


def erasure_bound():
    for hidden in (104, 105, 106):
        b = 114 - hidden
        weak = hidden - 102
        min_hidden_degree = 24 - (106 - hidden)
        for max_deficiency in range(b, 58):
            budget = hidden - max_deficiency * (b - 1)
            for inside in range(weak + 1):
                outside = weak - inside
                union_min = outside * min_hidden_degree - comb(outside, 2)
                min_excess = inside * (min_hidden_degree - b + 2)
                for excess in range(min_excess, budget + 1):
                    remaining = budget - excess
                    union_max = remaining + min(excess, outside * max_deficiency) + outside
                    assert union_min > union_max
    print("102-erasure certificate: no feasible obstruction at 104, 105 or 106 hidden sites")


if __name__ == "__main__":
    checks_petersen()
    checks_hs()
    boundary_control()
    erasure_bound()
