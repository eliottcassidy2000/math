"""Exact two-hole matching test on the five Platonic graphs and Petersen."""
from functools import cache
from itertools import combinations

import networkx as nx


def census(graph):
    graph = nx.convert_node_labels_to_integers(graph)
    n = len(graph)
    neighbors = [sum(1 << j for j in graph[i]) for i in range(n)]

    @cache
    def has_perfect_matching(mask):
        if mask == 0:
            return True
        bit = mask & -mask
        others = mask ^ bit
        available = neighbors[bit.bit_length()-1] & others
        while available:
            mate = available & -available
            if has_perfect_matching(others ^ mate):
                return True
            available ^= mate
        return False

    full = (1 << n)-1
    return sum(has_perfect_matching(full ^ (1 << i) ^ (1 << j))
               for i,j in combinations(range(n),2))


if __name__ == "__main__":
    for graph, expected in [(nx.tetrahedral_graph,6), (nx.octahedral_graph,15),
                            (nx.cubical_graph,16), (nx.dodecahedral_graph,190),
                            (nx.icosahedral_graph,66), (nx.petersen_graph,45),
                            (lambda: nx.complete_bipartite_graph(3,3),9)]:
        actual = census(graph())
        assert actual == expected
        print(graph.__name__, actual)
