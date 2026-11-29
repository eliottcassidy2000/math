"""Recover the height widths on the ten tetrahedral graph complement pairs."""
import json
from itertools import combinations, permutations
from pathlib import Path


def main():
    atlas = json.loads((Path(__file__).resolve().parents[1] /
                        "merged_metagraph_black_quotient_bridges_20261020/census_n5.json").read_text())
    vertices = tuple(range(4))  # 0, P, Q, R
    edges = frozenset(combinations(vertices, 2))
    letter = {(1, 0, 0): (0, 1), (0, 1, 0): (0, 2), (0, 0, 1): (0, 3),
              (2, 0, 0): (2, 3), (2, 1, 0): (1, 3), (2, 0, 1): (1, 2),
              (1, 1, 1): (0, 0), (0, 1, 1): (1, 1), (1, 0, 1): (2, 2),
              (1, 1, 0): (3, 3)}
    heights = {v: set() for v in letter.values()}
    owners = {v: set() for v in letter.values()}
    for mask, owner in enumerate(atlas["pi"]):
        bits = [(mask >> i) & 1 for i in range(6)]
        v = letter.get((bits[2] + bits[5], bits[1], bits[3]))
        if v is not None:
            owner_class = atlas["nodes"][owner]["classes"][0]
            heights[v].add(atlas["classes"][owner_class]["H"])
            owners[v].add(owner)

    # Adjacency in the proper-divisor graph changes a single exponent by one.
    for d, v in letter.items():
        degree = sum(sum(abs(i - j) for i, j in zip(d, other)) == 1 for other in letter)
        assert len(owners[v]) == 1 + degree - 2 * (d == (1, 1, 1))
        assert len(heights[v]) == len(owners[v]) - (degree == 4)
    assert sum(map(len, owners.values())) == 36
    assert sum(map(len, heights.values())) == 34

    def key(graph):
        return frozenset((graph, edges - graph))

    widths = {}
    for i in vertices:
        graph = frozenset(e for e in edges if i in e)
        widths[key(graph)] = len(heights[i, i])
        assert widths[key(graph)] == (2 if i == 0 else 4)
        assert (len(owners[i, i]) == 5) == (i in (2, 3))
    for order in permutations(vertices):
        parity = sum(a > b for a, b in combinations(order, 2)) % 2
        if parity:
            continue
        graph = frozenset(tuple(sorted(e)) for e in zip(order, order[1:]))
        endpoints = tuple(sorted((order[0], order[3])))
        middle = tuple(sorted((order[1], order[2])))
        w = len(heights[endpoints])
        assert w == len(heights[middle]) == (4 if (0, 1) in (endpoints, middle) else 3)
        widths[key(graph)] = w
    assert len(widths) == 10

    def relabel(pair, p):
        return frozenset(frozenset(tuple(sorted((p[i], p[j]))) for i, j in graph)
                         for graph in pair)

    stabilizer = [p for p in permutations(vertices)
                  if all(widths[relabel(pair, p)] == w for pair, w in widths.items())]
    assert stabilizer == [(0, 1, 2, 3), (0, 1, 3, 2)]
    print("widths", sorted(widths.values()), "stabilizer", stabilizer)
    print("five-owner corners", [v for v in owners if len(owners[v]) == 5])


if __name__ == "__main__":
    main()
