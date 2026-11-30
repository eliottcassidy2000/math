"""Replay the odd-circuit certificates without numerical optimization."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import networkx as nx


def moore_graph():
    graph = nx.Graph()
    for half, step in ((0, 1), (1, 2)):
        for row in range(5):
            for col in range(5):
                graph.add_edge((half, row, col), (half, row, (col + step) % 5))
    for row in range(5):
        for col in range(5):
            for other in range(5):
                graph.add_edge((0, row, col), (1, other, (col + row * other) % 5))
    return graph


def edge(u, v):
    return tuple(sorted((u, v)))


def pentagons(graph):
    found = set()
    for u, v in graph.edges:
        for a in set(graph[u]) - {v}:
            for b in set(graph[v]) - {u}:
                z, = set(graph[a]) & set(graph[b])
                walk = [u, v, b, z, a]
                found.add(tuple(sorted(edge(walk[i - 1], walk[i]) for i in range(5))))
    return found


def check_dual(graph, anchor):
    u, v = anchor
    loads = Counter()
    weights = Counter()
    for cycle in pentagons(graph):
        vertices = set(x for pair in cycle for x in pair)
        ends = len(vertices & {u, v})
        if ends:
            num = {2: 260, 1: 104}[ends]
        else:
            near = sum(bool(vertices & set(graph[x])) for x in (u, v))
            num = [134, 131, 128][near]
        weights[num] += 1
        loads.update({e: num for e in cycle})
    assert len(loads) == 175 and sum(weights.values()) == 1260
    assert all(w == 4680 * (1 + (e == anchor)) for e, w in loads.items())
    value = Fraction(sum(k * v for k, v in weights.items()), 4680)
    assert value == Fraction(176, 5)
    return weights, value


def main():
    graph = moore_graph()
    assert graph.number_of_nodes() == 50 and graph.number_of_edges() == 175
    assert set(dict(graph.degree()).values()) == {7}
    for u, v in combinations(graph, 2):
        assert len(set(graph[u]) & set(graph[v])) == (0 if graph.has_edge(u, v) else 1)
    assert nx.node_connectivity(graph) == 7
    assert sum(u[0] == v[0] for u, v in graph.edges) == 50
    anchor = edge((0, 0, 0), (1, 0, 0))
    weights, value = check_dual(graph, anchor)
    print("Hoffman–Singleton dual pentagon counts by numerator /4680:", sorted(weights.items()))
    print("Two-anchor graph: 200 vertices, 5802 edges, beta 50, fractional cover", value)
    print("Integral/fractional ratio", 50 / value)
    anchors = [(0, r, j) for r in range(5) for j in (0, 2)][:7]
    assert not any(graph.has_edge(u, v) for u, v in combinations(anchors, 2))
    print("Seven independent anchors:", anchors)
    print("Seven-anchor ratio lower bound", Fraction(50, 1) / (35 + Fraction(7, 5)))


if __name__ == "__main__":
    main()
