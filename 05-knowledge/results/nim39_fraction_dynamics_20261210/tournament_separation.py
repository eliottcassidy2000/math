"""Verify the finite witnesses and the all-order tournament constructions."""
from itertools import combinations

WITNESSES = {
    5: "1100110111",
    6: "110011110110111",
    7: "111001111101111111101",
    8: "1100111111011111111111100101",
    9: "110101111111011111111111111100111101",
}
SMALL_MINIMUM = {5: 5, 6: 8, 7: 11, 8: 12, 9: 14}


def witness(n):
    bits = WITNESSES[n]
    edges = {(i, j) if c == '1' else (j, i)
             for (i, j), c in zip(combinations(range(n), 2), bits, strict=True)}
    return edges


def construction(n):
    edges = set()
    for i, j in combinations(range(n), 2):
        if (j < 5 or i >= n - 5) and j - i > 2:
            edges.add((j, i))
        else:
            edges.add((i, j))
    chain = [0, *range(5, n - 5), n - 5]
    for i, j in zip(chain, chain[1:]):
        edges.remove((i, j))
        edges.add((j, i))
    return edges


def check(n, edges):
    vertices = range(n)
    out = [sum(1 << j for i, j in edges if i == v) for v in vertices]
    all_vertices = (1 << n) - 1
    reach = [mask | (1 << v) for v, mask in enumerate(out)]
    for v in vertices:
        for u in vertices:
            if reach[u] & (1 << v):
                reach[u] |= reach[v]
    assert all(mask == all_vertices for mask in reach)
    meet = [all_vertices] * n
    triples = 0
    for i, j, k in combinations(vertices, 3):
        if ((i, j) in edges) == ((j, k) in edges) == ((k, i) in edges):
            mask = (1 << i) | (1 << j) | (1 << k)
            triples += 1
            for v in (i, j, k):
                meet[v] &= mask
    assert meet == [1 << v for v in vertices]
    assert triples == SMALL_MINIMUM.get(n, n + 4)


if __name__ == "__main__":
    for n in range(5, 81):
        check(n, witness(n) if n < 10 else construction(n))
    minimum = [0] + [float('inf')] * 200
    for n in range(5, 201):
        minimum[n] = min(minimum[n-b] + SMALL_MINIMUM.get(b, b+4)
                         for b in range(5, n+1))
        if n >= 10:
            assert minimum[n] == n + [0, 2, 4, 4, 4][n % 5]
    print("Strong separation witnesses 5–80 and unrestricted component sums 5–200 verified.")
