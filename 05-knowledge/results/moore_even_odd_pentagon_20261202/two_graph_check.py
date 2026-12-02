"""Exact small controls for the degree-57 two-graph equivalence."""

from collections import Counter
from itertools import combinations


def graph(order, edges):
    adjacency = [[0] * order for _ in range(order)]
    for i, j in edges:
        assert i != j
        adjacency[i][j] = adjacency[j][i] = 1
    return adjacency


def petersen():
    labels = list(combinations(range(5), 2))
    edges = [(i, j) for i, j in combinations(range(10), 2)
             if set(labels[i]).isdisjoint(labels[j])]
    return graph(10, edges)


def hoffman_singleton():
    # Five pentagons and five pentagrams, with cross incidence l = ik+j.
    edges = []
    for i in range(5):
        for j in range(5):
            edges.append((5*i + j, 5*i + (j+1) % 5))
            edges.append((25 + 5*i + j, 25 + 5*i + (j+2) % 5))
            for k in range(5):
                edges.append((5*i + j, 25 + 5*k + (i*k+j) % 5))
    return graph(50, edges)


def check_moore(adjacency):
    degree = sum(adjacency[0])
    n = len(adjacency)
    assert n == degree**2 + 1
    assert all(sum(row) == degree for row in adjacency)
    for i, j in combinations(range(n), 2):
        common = sum(a*b for a, b in zip(adjacency[i], adjacency[j]))
        assert common == 1 - adjacency[i][j]


def odd_triples(adjacency):
    return {(i, j, k) for i, j, k in combinations(range(len(adjacency)), 3)
            if adjacency[i][j] ^ adjacency[j][k] ^ adjacency[k][i]}


def pair_levels(triples):
    return Counter(pair for triple in triples for pair in combinations(triple, 2))


def invert_link(triples, n, degree, root):
    others = [v for v in range(n) if v != root]
    link = graph(n, [(i, j) for i, j in combinations(others, 2)
                     if tuple(sorted((root, i, j))) in triples])
    levels = {i: sum(link[i]) for i in others}
    sparse = [value for value, count in Counter(levels.values()).items()
              if count == degree]
    assert len(sparse) == 1
    neighbors = {i for i in others if levels[i] == sparse[0]}
    complement = sparse[0] != n - 2*degree
    edges = [(root, i) for i in neighbors]
    for i, j in combinations(others, 2):
        if link[i][j] ^ complement ^ (i in neighbors) ^ (j in neighbors):
            edges.append((i, j))
    return graph(n, edges)


def check_observers(adjacency, expected):
    n = len(adjacency)
    pair_signs = [[0] * n for _ in range(n)]
    first = [[0] * n for _ in range(n)]
    second = [[0] * n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        sign = (-1)**((17*i + j + i*j) % 5)
        relative = 1 - 2*adjacency[i][j]
        first[i][j], first[j][i] = sign, -sign
        second[i][j], second[j][i] = sign*relative, -sign*relative
    # Give the observers independent vertex switches before comparing.
    for i, j in combinations(range(n), 2):
        flip_first = (-1)**((i % 3 == 0) + (j % 3 == 0))
        flip_second = (-1)**((i % 7 == 2) + (j % 7 == 2))
        for u, v in [(i, j), (j, i)]:
            pair_signs[u][v] = first[u][v]*flip_first * second[u][v]*flip_second
        assert pair_signs[i][j] == pair_signs[j][i]
    observed = {(i, j, k) for i, j, k in combinations(range(n), 3)
                if pair_signs[i][j]*pair_signs[j][k]*pair_signs[k][i] == -1}
    assert observed == expected
    for i, j in combinations(range(n), 2):
        gram = sum(a*b for a, b in zip(pair_signs[i], pair_signs[j]))
        assert abs(gram) == 24


def main():
    pentagon = graph(5, [(i, (i+1) % 5) for i in range(5)])
    for adjacency, expected in [(pentagon, {1: 2, 2: 2}), (petersen(), {4: 9}),
                                (hoffman_singleton(), {12: 42, 36: 7})]:
        check_moore(adjacency)
        n = len(adjacency)
        degree = sum(adjacency[0])
        triples = odd_triples(adjacency)
        levels = pair_levels(triples)
        for root in range(n):
            assert Counter(levels[tuple(sorted((root, i)))] for i in range(n)
                           if i != root) == expected
        assert all(sum(t in triples for t in combinations(quad, 3)) % 2 == 0
                   for quad in combinations(range(n), 4))
        print(f"degree {degree}, rooted codegree multiplicities {expected}")
        if degree == 7:
            reverse = set(combinations(range(n), 3)) - triples
            for root in range(n):
                assert invert_link(triples, n, degree, root) == adjacency
                assert invert_link(reverse, n, degree, root) == adjacency
            check_observers(adjacency, triples)
            perturbed = [row.copy() for row in adjacency]
            perturbed[0][1] ^= 1
            perturbed[1][0] ^= 1
            assert set(pair_levels(odd_triples(perturbed)).values()) - {12, 36}
            print("both link polarities reconstructed at all 50 roots; one edge edit rejected")

    n, d = 3250, 57
    assert n - 2*d == 3136 and 2*d - 2 == 112
    assert {(n-2) - 2*c for c in (3136, 112)} == {-3024, 3024}
    assert n-1 < 2*3024 and n-1-3024 == 225
    assert 225 + n*3024 == 3135**2 and (n-1-3135)//2 == d
    assert 4*56+1 == 225 and n-2-4*d+4 == 3024
    print("degree 57, absolute Gram 3024, positive row sum 3135")


if __name__ == "__main__":
    main()
