"""Exact certificates for the matching-cut and 30,240 incidence notes."""

from collections import Counter
from itertools import combinations, product
from math import factorial


def hoffman_singleton():
    adj = [set() for _ in range(50)]

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)

    for i, a in product(range(5), repeat=2):
        edge(5*i+a, 5*i+(a+1) % 5)
        edge(25+5*i+a, 25+5*i+(a+2) % 5)
        for j in range(5):
            edge(5*i+a, 25+5*j+(a+i*j) % 5)
    return adj


def check_witness(adj, matching):
    """Directed edges are specified tail first, both shores determined by M."""
    assert sorted(v for e in matching for v in e) == list(range(len(adj)))
    assert all(h in adj[t] for t, h in matching)
    heads = {h for t, h in matching}
    return sum(len(adj[t] & heads) - 1 for t, h in matching)


def check_petersen():
    vertices = list(combinations(range(5), 2))
    adj = [{j for j, w in enumerate(vertices) if not set(v).intersection(w)}
           for v in vertices]

    def perfect(unused):
        if not unused:
            yield []
            return
        v = min(unused)
        for w in unused & adj[v]:
            for rest in perfect(unused - {v, w}):
                yield [(v, w)] + rest

    count = 0
    for matching in perfect(set(range(10))):
        dist = Counter()
        for flips in product((False, True), repeat=5):
            directed = [edge[::-1] if flip else edge for edge, flip in zip(matching, flips)]
            dist[check_witness(adj, directed)] += 1
        assert dist == {0: 2, 4: 10, 6: 20}
        count += 1
    assert count == 6

    # Permutations in the two stabilizers producing one transposition.
    def idx(a, b):
        return vertices.index(tuple(sorted((a, b))))

    ground = [1, 0, 2, 3, 4]
    h = [idx(ground[a], ground[b]) for a, b in vertices]
    k = list(range(10))
    for u, v in [(idx(0, 1), idx(1, 2)), (idx(2, 4), idx(0, 3))]:
        k[u], k[v] = k[v], k[u]
    hk = [h[k[i]] for i in range(10)]
    cube = [hk[hk[hk[i]]] for i in range(10)]
    moved = {i for i in range(10) if i != cube[i]}
    assert moved == {idx(0, 4), idx(1, 4)}


# Directed pair j before flips is (BASE_PARTNERS[j], 25+j).
BASE_PARTNERS = [
    15, 21, 17, 3, 24, 13, 5, 6, 11, 4, 8, 12, 2,
    20, 18, 16, 1, 9, 19, 22, 0, 7, 14, 10, 23,
]
FLIP_MASKS = {
    40: 2262751, 44: 60917, 46: 60918, 48: 52725, 50: 28148, 52: 28149,
    54: 3071, 56: 1023, 58: 991, 60: 1022, 62: 975, 64: 223, 66: 509,
    68: 95, 70: 31, 72: 63, 74: 94, 76: 123, 78: 15, 80: 62, 82: 53,
    84: 13, 86: 7, 88: 49, 90: 5, 92: 3, 94: 40, 96: 1, 100: 0,
}
WITNESS_42 = [
    (40, 0), (43, 5), (32, 6), (46, 7), (41, 8), (29, 9), (26, 11),
    (27, 12), (16, 17), (19, 18), (24, 20), (22, 21), (28, 25),
    (13, 30), (1, 31), (3, 33), (4, 34), (37, 35), (15, 36),
    (14, 38), (10, 39), (44, 42), (48, 45), (2, 47), (23, 49),
]


def check_spectrum_witnesses(adj):
    for score, mask in FLIP_MASKS.items():
        directed = [(25+j, v) if (mask >> j) & 1 else (v, 25+j)
                    for j, v in enumerate(BASE_PARTNERS)]
        assert check_witness(adj, directed) == score
    assert check_witness(adj, WITNESS_42) == 42
    assert set(FLIP_MASKS) | {42} == set(range(40, 98, 2)) | {100}


def pentagons(adj):
    """List all simple length-five cycles, once per dihedral orbit."""
    for u in range(len(adj)):
        for v in adj[u]:
            for w in adj[v] - {u}:
                for x in adj[w] - {u, v}:
                    for y in (adj[x] & adj[u]) - {v, w}:
                        cycle = (u, v, w, x, y)
                        if min(cycle) == u and v < y:
                            yield cycle


def pentagonal_components(adj, sites):
    remaining = set(sites)
    blocks = []
    while remaining:
        block = set()
        stack = [remaining.pop()]
        while stack:
            v = stack.pop()
            block.add(v)
            more = adj[v] & remaining
            stack.extend(more)
            remaining -= more
        assert len(block) == 5 and all(len(adj[v] & block) == 2 for v in block)
        blocks.append(block)
    return blocks


def check_charts(adj):
    cycles = list(pentagons(adj))
    assert len(cycles) == 1260

    def partner(v, block):
        unique, = adj[v] & block
        return unique

    for positive in cycles:
        base = set(positive)
        opposite = set.union(*(adj[v] for v in positive)) - base
        other_rows = pentagonal_components(adj, set(range(50)) - base - opposite)
        columns = pentagonal_components(adj, opposite)
        assert len(other_rows) == 4 and len(columns) == 5

        # Transport the positive row's symbol a to every column and back
        # through column zero to label the other four rows.
        right = [[partner(v, block) for v in positive] for block in columns]
        left = [positive] + [[partner(v, block) for v in right[0]] for block in other_rows]
        assert all(row[(a+1) % 5] in adj[row[a]] for row in left for a in range(5))
        assert all(col[(b+2) % 5] in adj[col[b]] for col in right for b in range(5))
        deltas = [[col.index(partner(row[0], set(col))) for col in right] for row in left]
        for i, row in enumerate(left):
            for j, col in enumerate(right):
                assert all(col[(a+deltas[i][j]) % 5] in adj[row[a]] for a in range(5))

        # Normalize each possible negative row to index one. It then reads
        # off the five column indices; their unit column reads off row indices.
        for negative in range(1, 5):
            columns_j = deltas[negative]
            assert set(columns_j) == set(range(5))
            unit = columns_j.index(1)
            rows_i = [row[unit] for row in deltas]
            assert set(rows_i) == set(range(5))
            assert rows_i[0] == 0 and rows_i[negative] == 1
            assert all(deltas[i][j] == rows_i[i]*columns_j[j] % 5
                       for i, j in product(range(5), repeat=2))
    return len(cycles)*4


if __name__ == "__main__":
    assert factorial(10)//factorial(5) == 30240
    assert sum(d for d in range(1, 30241) if 30240 % d == 0) == 4*30240
    assert 30240 % sum(map(int, str(30240))) == 0
    check_petersen()
    graph = hoffman_singleton()
    check_spectrum_witnesses(graph)
    charts = check_charts(graph)
    print("Petersen: 6 matchings x 32 orientations; stabilizer transposition verified")
    print("Hoffman–Singleton: even costs 40 through 96 and 100 witnessed")
    print(f"Hoffman–Singleton: {charts} ordered anticomplete pentagon pairs normalized")
