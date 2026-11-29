"""Enumerate the complete three-strip candidate space at one root of two Moore graphs."""
from collections import Counter
from itertools import combinations, product

from last_move import hoffman_edge, square_count


def families(graph, root):
    degree = len(graph[root])
    original = [sum(1 << w for w in neighbors) for neighbors in graph]
    histogram = Counter()
    for heads in combinations(sorted(graph[root]), 3):
        branches = [graph[h] - {root} for h in heads]
        sites = set(branches[0])
        rings = []
        while sites:
            start = min(sites)
            ring = []
            vertex = start
            while True:
                branch = len(ring) % 3
                if branch == 0:
                    sites.remove(vertex)
                ring.append(vertex)
                vertex, = graph[vertex] & branches[(branch + 1) % 3]
                if vertex == start:
                    break
            assert len(ring) % 3 == 0 and len(ring) >= 6
            rings.append(ring)

        triangle_safe = 0
        for masks in product(range(8), repeat=len(rings)):
            rows = original.copy()
            expected_squares = 0
            legal = True
            for ring, mask in zip(rings, masks):
                length = len(ring) // 3
                k = mask.bit_count()
                legal &= k != 1 and (k != 3 or length > 2)
                expected_squares += k * length * (degree - 3)
                if length > 2:
                    expected_squares += k * (k - 1) // 2 * length
                for index, src in enumerate(ring):
                    if mask >> (index % 3) & 1:
                        for dst in (ring[(index + 1) % len(ring)], ring[index - 2]):
                            rows[src] ^= 1 << dst
                            rows[dst] ^= 1 << src
            assert all(row.bit_count() == degree for row in rows)
            has_triangle = any(rows[v] & rows[w] for w in range(len(rows))
                               for v in range(w) if rows[w] >> v & 1)
            assert has_triangle == (not legal)
            if legal:
                triangle_safe += 1
                assert square_count(rows) == expected_squares
                histogram[expected_squares] += 1
        choices = 1
        for ring in rings:
            choices *= 4 if len(ring) == 6 else 5
        assert triangle_safe == choices
    return dict(sorted(histogram.items()))


if __name__ == '__main__':
    pairs = list(combinations(range(5), 2))
    petersen = [{j for j, other in enumerate(pairs) if set(pair).isdisjoint(other)}
                for pair in pairs]
    hoffman_singleton = [{w for w in range(50) if hoffman_edge(v, w)} for v in range(50)]
    for graph in (petersen, hoffman_singleton):
        print(len(graph), families(graph, 0))
