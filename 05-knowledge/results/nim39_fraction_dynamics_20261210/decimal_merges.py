"""Exact merge costs by leaf subset. See DECIMAL-MERGES.md."""
from collections import Counter
from itertools import combinations, product


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            j = v.bit_length()
            if j in basis:
                v ^= basis[j]
            else:
                basis[j] = v
                break
    return len(basis)


def merges(vertices, adjacent):
    n = len(vertices)
    neighbors = [sum((1 << j) for j, y in enumerate(vertices)
                     if i != j and adjacent(x, y)) for i, x in enumerate(vertices)]
    width = []
    optimum = []
    paths = []
    for s in range(1 << n):
        if not s:
            width.append(0)
            optimum.append(0)
            paths.append(0)
            continue
        rows = [(m & ~s) | (1 << n) for i, m in enumerate(neighbors) if s >> i & 1]
        width.append(rank(rows)-1)
        if s & (s-1) == 0:
            optimum.append(0)
            paths.append(1)
            continue
        best = n+1
        u = (s-1) & s
        while u > (s ^ u):
            v = s ^ u
            value = max(optimum[u], optimum[v], width[s])
            best = min(best, value)
            u = (u-1) & s
        optimum.append(best)
        paths.append(0)
    # Count all binary trees at the root budget, including nonoptimal subtrees.
    for s in range(1, 1 << n):
        if width[s] > optimum[-1] or s & (s-1) == 0:
            continue
        u = (s-1) & s
        while u > (s ^ u):
            paths[s] += paths[u]*paths[s ^ u]
            u = (u-1) & s
    return optimum[-1], paths[-1], Counter(width[1:])


def digits():
    # All partitions, represented by arbitrary colors on four endings.
    results = set()
    for f in product(range(4), repeat=4):
        costs = []
        for k in range(1, 5):
            if any(len({tuple(f[(i+t) % 4] for t in offsets) for i in range(4)}) == 4
                   for offsets in combinations(range(4), k)):
                costs.append(k)
                break
        diff = frozenset(min(j-i, 4-j+i) for i, j in combinations(range(4), 2)
                         if f[i] == f[j])
        results.add((tuple(sorted(Counter(f).values())), tuple(sorted(diff)), sum(costs)))
    assert results == {((1,1,1,1), (), 1), ((1,1,2), (1,), 2), ((1,1,2), (2,), 2),
                       ((2,2), (1,), 2), ((2,2), (2,), 0), ((1,3), (1,2), 3),
                       ((4,), (1,2), 0)}


def icosahedron(i, j):
    i, j = sorted((i, j))
    if i == 0:
        return 1 <= j <= 5
    if j == 11:
        return 6 <= i <= 10
    if i <= 5 < j:
        return (j-i) % 5 in (0, 1)
    return (j-i) % 5 in (1, 4)


if __name__ == "__main__":
    digits()
    graphs = {"K5": (range(5), lambda x, y: True),
              "K3,3": (range(6), lambda x, y: (x < 3) != (y < 3)),
              "P4": (range(4), lambda x, y: abs(x-y) == 1),
              "C5": (range(5), lambda x, y: (x-y) % 5 in (1, 4)),
              "cube": (range(8), lambda x, y: (x ^ y).bit_count() == 1),
              "Petersen": (list(map(set, combinations(range(5), 2))), set.isdisjoint),
              "tetrahedron": (range(4), lambda x, y: True),
              "octahedron": (range(6), lambda x, y: x//2 != y//2),
              "icosahedron": (range(12), icosahedron)}
    for name, args in graphs.items():
        print(name, *merges(*args))

