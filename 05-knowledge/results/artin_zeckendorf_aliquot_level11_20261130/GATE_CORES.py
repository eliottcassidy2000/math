"""Enumerate homogeneous transitive receivers attached to at most five boundary vertices."""
from itertools import combinations, permutations
from math import comb


def boundary_polynomials(n, k):
    edges = list(combinations(range(n), 2))
    index = {edge: j for j, edge in enumerate(edges)}
    count = 1 << len(edges)
    polys = [[0] * (n + 2) for _ in range(count)]
    for word in permutations(range(n)):
        gaps = {i for i in range(n + 1)
                if (i == 0 or word[i - 1] < k) and (i == n or word[i] >= k)}
        fixed = {}
        optional = {}
        for i in range(1, n):
            x, y = word[i - 1:i + 1]
            edge_bit = index[min(x, y), max(x, y)]
            table = optional if i in gaps else fixed
            table[edge_bit] = int(x > y)
        fixed_bits = sum(1 << b for b in fixed)
        forward_word = sum(value << b for b, value in fixed.items())
        for orientation in range(forward_word, count):
            if orientation & fixed_bits != forward_word:
                continue
            required = sum(((orientation >> bit) & 1) != forward
                           for bit, forward in optional.items())
            for j in range(required + 1):
                polys[orientation][len(gaps) - j] += (-1) ** j * comb(required, j)
    return edges, [tuple(poly) for poly in polys]


def evaluate(poly, d):
    return sum(c * b ** d for b, c in enumerate(poly))


def main():
    edges, polys = boundary_polynomials(4, 2)
    marked = [(0, 1), (0, 2), (1, 3), (2, 3)]
    gate = sum(1 << edges.index(e) for e in marked)
    assert polys[gate][:4] == (0, -1, 4, 2)
    assert polys[gate ^ (1 << edges.index((0, 3)))][:4] == (0, -5, 4, 2)

    midpoints = set()
    all_signatures = set()
    for k in range(6):
        edges, polys = boundary_polynomials(5, k)
        all_signatures.update(polys)
        if k == 2:
            core = sum(1 << edges.index(e) for e in [(0, 4), (1, 2)])
            assert polys[core][:4] == (-1, -3, 9, 4)
            assert polys[core ^ (1 << edges.index((2, 4)))][:4] == (-1, -1, 9, 4)
        for mask, lower in enumerate(polys):
            assert not any(lower[4:])
            for bit in range(10):
                upper = polys[mask ^ (1 << bit)]
                if upper[1] - lower[1] == 2 and upper[2:] == lower[2:] and any(lower[2:]):
                    midpoints.add((lower[1] + 1, lower[2], lower[3]))
    expected = {(0, 6, 0), (0, 12, 0), (0, 9, 4), (-2, 9, 0),
                (-2, 9, 4), (-10, 9, 12)}
    assert midpoints == expected
    e61 = 2 ** 60 * (2 ** 61 - 1)
    hits = {(p, d) for p in all_signatures for d in range(129)
            if evaluate(p, d) in (e61 - 1, e61 + 1)}
    assert not hits
    print("midpoint coefficient triples (constant, binary, ternary):", sorted(midpoints))
    print("distinct endpoint polynomials:", len(all_signatures))
    print("E61 neighbor hits at widths 0..128:", len(hits))
    assert 3 ** 19 > 1922 * 2 ** 19


if __name__ == "__main__":
    main()
