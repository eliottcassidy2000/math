"""Compare the branch formula to all base cuts, then measure actual support distances."""
from collections import deque
from itertools import combinations_with_replacement
from random import Random


def theta(lengths):
    paths = []
    next_vertex = 2
    for length in lengths:
        interior = list(range(next_vertex, next_vertex + length - 1))
        next_vertex += length - 1
        paths.append(list(zip([0] + interior, interior + [1])))
    return paths, next_vertex


def verify(lengths, weights):
    paths, size = theta(lengths)
    edge_weight = lambda edge: weights[edge[0]] * weights[edge[1]]
    minimum = [min(map(edge_weight, path)) for path in paths]
    totals = [sum(v for v, l in zip(minimum, lengths) if l % 2 == p) for p in (0, 1)]
    edges = sum(paths, [])
    minimum_loss = min(sum(edge_weight(e) for e in edges if ((cut >> e[0]) ^ (cut >> e[1])) & 1 == 0)
                       for cut in range(1 << (size - 1)))
    assert minimum_loss == min(totals)
    outputs = []
    for p in (0, 1):
        if totals[p] != minimum_loss:
            continue
        deleted = {min(path, key=edge_weight) for path in paths if len(path) % 2 == p}
        adjacency = [[] for _ in weights]
        for u, v in set(edges) - deleted:
            adjacency[u].append(v)
            adjacency[v].append(u)
        gamma = 0
        for u, v in deleted:
            distance = {u: 0}
            queue = deque([u])
            while queue:
                a = queue.popleft()
                for b in adjacency[a]:
                    if b not in distance:
                        distance[b] = distance[a]+1
                        queue.append(b)
            gamma += edge_weight((u, v)) * (distance[v]+1)**2
        k = min(l for l in lengths if l % 2 != p)
        assert gamma == sum(m*(l+k)**2 for l,m in zip(lengths,minimum) if l%2==p)
        assert gamma <= sum(weights)**2
        outputs.append(gamma)
    return outputs


if __name__ == '__main__':
    rng = Random(230053)
    tests = 0
    for branches in (2,3,4):
        for shape in combinations_with_replacement(range(1,7), branches):
            if len({l%2 for l in shape}) != 2 or shape.count(1)>1 or shape[0]+shape[1]<4:
                continue
            paths, size = theta(shape)
            if size>10:
                continue
            for weights in ([1]*size, [rng.randint(1,10) for _ in range(size)]):
                verify(shape, weights)
                tests += 1
    assert 74 in verify([2,4,3,3],[1]*10)
    assert verify([1,3,4,4],[10,10,1,10,10,10,10,10,10,10]) == [2990]
    assert verify([2,3],[1]*5)==[25,25]
    print(f'{tests} shape-weight checks; mixed lengths 5 and 7 give 74. The direct-edge test gives 2990.')
