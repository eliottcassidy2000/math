"""Independent graph checks. Pass A56 or S56 to emit an undirected edge list."""
from collections import Counter
from itertools import combinations
import sys

from check_six import chart, example
from check_symmetric import build


def graph(matchings):
    adj = [set() for _ in range(3250)]

    def add(i, j):
        assert i != j and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)

    for i in range(57):
        add(0, i+1)
        for x in range(56):
            add(i+1, 58+56*i+x)
    for (i, j), perm in matchings.items():
        if i < j:
            for x, y in enumerate(perm):
                add(58+56*i+x, 58+56*j+y-8)
    return adj


def verify(adj):
    assert Counter(map(len, adj)) == {5: 2968, 57: 282}
    used = set()
    for x, row in enumerate(adj):
        for a, b in combinations(sorted(row), 2):
            assert b not in adj[a], (x, a, b, "triangle")
            assert (a, b) not in used, (x, a, b, "repeated pair")
            used.add((a, b))
    edge_count = sum(map(len, adj))//2
    for i, j in combinations(range(4), 2):
        for a in range(58+56*i, 114+56*i):
            for b in range(58+56*j, 114+56*j):
                assert (b in adj[a]) + ((a, b) in used) == 1
    assert edge_count == 15457
    return edge_count, len(used)


if __name__ == "__main__":
    charts = {"A56": lambda: chart(example()), "S56": build}
    if len(sys.argv) == 1:
        for name, make in charts.items():
            edges, pairs = verify(graph(make()))
            print(name, edges, "edges,", pairs, "two-step pairs; girth at least five")
    elif len(sys.argv) == 2 and sys.argv[1] in charts:
        adj = graph(charts[sys.argv[1]]())
        verify(adj)
        for a, row in enumerate(adj):
            for b in sorted(row):
                if a < b:
                    print(a, b)
    else:
        raise SystemExit("usage: python3 -B check_graphs.py [A56|S56]")
