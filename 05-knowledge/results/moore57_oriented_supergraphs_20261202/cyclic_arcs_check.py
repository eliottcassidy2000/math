"""Exact witness-count distribution and literal cyclic-triangle controls."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb
from pathlib import Path
from runpy import run_path


def distribution(n, d, maximum):
    """Numerators arise by three rounds of draws in a three-colour Polya urn."""
    a, b = d-1, n-2*d
    choose = [[comb(i,j) for j in range(i+1)] for i in range(2*a+1)]
    weights = [[0]*(2*a+1) for _ in range(maximum+1)]
    # The first two groups contain the private graph neighbors of each endpoint.
    for left_a in range(min(a, maximum)+1):
        for right_a in range(a-left_a+1):
            middle_a = a-left_a-right_a
            for right_b in range(min(a, maximum-left_a)+1):
                factor = choose[right_a+right_b][right_b]
                row = weights[left_a+right_b]
                for left_b in range(a-right_b+1):
                    middle_b = a-left_b-right_b
                    row[middle_a+middle_b] += (choose[left_a+left_b][left_b] * factor
                                              * choose[middle_a+middle_b][middle_b])
    denominator = comb(a+2,2) * comb(2*a+2,a) * comb(2*a+2+b,b)
    counts = [0]*(maximum+1)
    for s in range(2*a+1):
        for c in range(min(b,maximum)+1):
            weight = comb(s+c,c)*comb(2*a-s+1+b-c,2*a-s+1)
            for h in range(maximum-c+1):
                counts[h+c] += weight*weights[h][s]
    return [Fraction(count,denominator) for count in counts]


def witness_count(graph, order, x, y):
    rank = {v:i for i,v in enumerate(order)}
    def arc(a,b):
        return (rank[a] < rank[b]) != (b in graph[a])
    if arc(x,y):
        x, y = y, x
    return sum(arc(x,z) and arc(z,y) for z in order if z not in (x,y))


def exhaustive(graph, edge):
    counts = Counter(witness_count(graph,order,*edge) for order in permutations(graph))
    N = sum(counts.values())
    probabilities = distribution(len(graph),len(graph[edge[0]]),len(graph)-2)
    assert probabilities == [Fraction(counts[k],N) for k in range(len(graph)-1)]


def missed(graph, order):
    return sum(witness_count(graph,order,u,v) == 0 for u in graph for v in graph[u] if u < v)


def petersen_orders():
    graph = {(i,t): {((i+j)%5,t) for j in ((1,-1) if t == 0 else (2,-2))} | {(i,1-t)}
             for i,t in product(range(5),range(2))}
    a,b = (0,0),(0,1)
    U,V = sorted(graph[b]-{a}), sorted(graph[a]-{b})
    # Choose z_i in distinct rows U as well as distinct columns V. At degree
    # three this also ensures the two z_i never exhaust the choices at any t.
    z = [next(iter(graph[u] & graph[v])) for u,v in zip(U,V)]
    orders = []
    for s in range(len(U)+1):
        rest = U[s:]
        w = [min(graph[t]-{b,*z}) for t in rest]
        initial = w+rest+U[:s]+[a,b]+z
        orders.append(initial+sorted(graph.keys()-set(initial)))
    v = V[0]
    initial = U+[a,b]+sorted(graph[v]-{a})+[v]
    orders.append(initial+sorted(graph.keys()-set(initial)))
    assert [missed(graph,order) for order in orders] == [1,2,3,4]
    zero = next(order for order in permutations(graph) if missed(graph,order)==0)
    assert missed(graph,zero) == 0
    print("Petersen explicit missed-edge counts: 0 to 4")


def branch_orders():
    source = Path(__file__).resolve().parents[1]/"berggren_sixth_moore_deletions_20261202"/"construction_check.py"
    adjacent = run_path(str(source))["classical_adjacency"]
    vertices = list(product(range(2),range(5),range(5)))
    graph = {v:{w for w in vertices if adjacent(v,w)} for v in vertices}
    minimum = len(graph)
    for root in vertices:
        heads = sorted(graph[root])
        blocks = [sorted(graph[h]-{root}) for h in heads]
        for i in range(1,len(blocks)):
            sites = set(blocks[i])
            blocks[i] = [next(iter(graph[v] & sites)) for v in blocks[i-1]]
            if i >= 2 and blocks[i][0] in graph[blocks[i-2][-1]]:
                blocks[i][0],blocks[i][1] = blocks[i][1],blocks[i][0]
        cut = len(heads)//2
        order = (heads[cut:] + [v for block in blocks[:cut] for v in block] + [root] +
                 [v for block in blocks[cut:] for v in block] + heads[:cut])
        minimum = min(minimum, min(witness_count(graph,order,u,v)
                                   for u in graph for v in graph[u] if u < v))
    assert minimum >= 2*7-4
    print("Hoffman–Singleton branch orders at all 50 roots, minimum witnesses:",minimum)


if __name__ == "__main__":
    for n in (5,6):
        graph = {i:{(i-1)%n,(i+1)%n} for i in range(n)}
        exhaustive(graph,(0,1))
    cube = {i:{i^1,i^2,i^4} for i in range(8)}
    exhaustive(cube,(0,1))
    petersen_orders()
    branch_orders()
    probs = distribution(3250,57,45)
    expected0 = 92625*probs[0]
    expected44 = 92625*sum(probs[:45])
    expected45 = 92625*sum(probs)
    assert 0 < expected0 < Fraction(14,10**34)
    assert Fraction(880,1000) < expected44 < Fraction(881,1000)
    assert Fraction(1543,1000) < expected45 < Fraction(1544,1000)
    print("expected edge counts with at most 0, 44, 45 witnesses:",
          *(float(x) for x in (expected0,expected44,expected45)))
