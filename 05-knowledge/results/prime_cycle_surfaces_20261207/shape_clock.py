"""Figurate coefficients, first-return primes and actual boundary cycles."""
from itertools import combinations
from math import comb, isqrt

import networkx as nx


def cycles_after_removal(g):
    removed = g.copy()
    removed.remove_node(0)
    first = min(removed)
    def count(path, visited):
        here = path[-1]
        if len(path) == len(removed):
            return int(removed.has_edge(first, here) and path[1] < here)
        return sum(count(path+[j], visited | {j}) for j in removed[here] if j not in visited)
    bare = count([first], {first})
    if bare:
        return bare, 0
    planar, drawing = nx.check_planarity(g)
    assert planar
    used = set()
    candidates = set()
    for a, b in drawing.edges():
        if (a,b) in used:
            continue
        face = drawing.traverse_face(a,b,used)
        if 0 not in face:
            candidates.update(tuple(sorted((x,y))) for x,y in combinations(face,2)
                              if not removed.has_edge(x,y))
    viable = sum(any(len(path)==len(removed) for path in nx.all_simple_paths(removed,x,y))
                 for x,y in candidates)
    return bare, viable


def prime(x):
    return x>=2 and all(x%j for j in range(2,isqrt(x)+1))


def main():
    rows = [(nx.tetrahedral_graph,3,0,1,0), (nx.octahedral_graph,3,1,4,0),
            (nx.cubical_graph,4,1,0,3), (nx.icosahedral_graph,3,6,240,0),
            (nx.dodecahedral_graph,5,10,0,33)]
    for make,r,b,cycles,chords in rows:
        graph = make()
        vertices = len(graph)
        s = vertices-1
        d = max(1,vertices-4,b)
        order = 2**d+1
        depth = (s-3)//2
        assert (depth+2)**2-(depth+1)**2 == s and d == max(1,2*depth)
        assert prime(s) and prime(order) and pow(2,d,order)==order-1
        assert b==vertices-1-graph.degree[0]*(r-2)
        polygon_sum = 0
        for n in range(1,31):
            polygon_sum += n+(s-2)*comb(n,2)
            platonic = comb(n+2,3)+(vertices-4)*comb(n+1,3)+b*comb(n,3)
            assert platonic==polygon_sum+b*comb(n,3)
        assert cycles_after_removal(graph)==(cycles,chords)
        print(make.__name__,s,(1,vertices-4,b),d,order,cycles,chords)


if __name__ == '__main__':
    main()
