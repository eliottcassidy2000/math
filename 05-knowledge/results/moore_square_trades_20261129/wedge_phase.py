"""Small exact controls for fixed-complement fibers, hexagon lifts, and square conflicts."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import comb, factorial, prod


def petersen_test():
    labels = list(combinations(range(5), 2))
    sites = range(len(labels))
    edges = [(i, j) for i, j in combinations(sites, 2) if set(labels[i]).isdisjoint(labels[j])]
    gaps = sorted(set(combinations(sites, 2)) - set(edges))
    edge_idx = {e: k for k, e in enumerate(edges)}
    gap_idx = {e: k for k, e in enumerate(gaps)}
    hexagons = []
    for chosen in combinations(sites, 6):
        for tail in permutations(chosen[1:]):
            if tail[0] > tail[-1]:
                continue
            seq = (chosen[0], *tail)
            arcs = list(zip(seq, seq[1:] + seq[:1]))
            if all(tuple(sorted(e)) in edge_idx for e in arcs):
                both = positive = 0
                for u, v in arcs:
                    bit = 1 << edge_idx[min(u,v), max(u,v)]
                    both |= bit
                    if u < v:
                        positive |= bit
                hexagons.append((both, positive))
    balanced = {}
    for orientation in range(1 << len(edges)):
        ins = [set() for _ in sites]
        outs = [set() for _ in sites]
        for k, (u, v) in enumerate(edges):
            if not orientation & (1 << k):
                u, v = v, u
            outs[u].add(v)
            ins[v].add(u)
        if any(len(out) not in (1, 2) for out in outs):
            continue
        mask = ones = 0
        for v in sites:
            for i in ins[v]:
                for j in outs[v]:
                    bit = 1 << gap_idx[min(i,j), max(i,j)]
                    assert not mask & bit
                    mask |= bit
                    if j < i:
                        ones |= bit
        c6 = sum((orientation & bits) in (pos, bits ^ pos) for bits, pos in hexagons)
        triples = 0
        for triple in combinations(sites, 3):
            pairs = list(zip(triple, triple[1:] + triple[:1]))
            if all(tuple(sorted(e)) in gap_idx for e in pairs):
                bits = [1 << gap_idx[tuple(sorted(e))] for e in pairs]
                if all(mask & bit for bit in bits):
                    turns = [bool(ones & bit) == (u < v) for (u,v),bit in zip(pairs,bits)]
                    triples += len(set(turns)) == 1
        assert triples == 2 * c6
        balanced[orientation] = mask, ones, c6

    assert len(hexagons) == 10
    assert 32 * sum(v[2] for v in balanced.values()) >= len(balanced) * len(hexagons)
    base = next(iter(balanced))
    mask, ones, _ = balanced[base]
    free = [1 << k for k in range(len(gaps)) if not mask & (1 << k)]
    options = [k for k in range(len(edges)) if base ^ (1 << k) in balanced]
    histogram = Counter()
    for word in range(1 << len(free)):
        fixed = ones | sum(bit for k,bit in enumerate(free) if word & (1 << k))
        orbit = {o ^ base for o,(m,one,_) in balanced.items() if fixed & m == one}
        singletons = [1 << k for k in options if (1 << k) in orbit]
        matched = [p for k in options if (1 << k) in orbit for p in edges[k]]
        assert len(matched) == len(set(matched))
        cube = {0}
        for bit in singletons:
            cube |= {x | bit for x in cube}
        assert cube == orbit
        histogram[len(singletons)] += 1
    print("Petersen balanced orientations", len(balanced), "directed hexagons summed",
          sum(v[2] for v in balanced.values()), "sample cube dimensions", sorted(histogram.items()))


def band_test(d, m):
    k = d // 2
    for j in range(k + 1):
        for flip in [False, True]:
            moves = defaultdict(lambda: [0, 0])
            ins = [set() for _ in range(2 * m)]
            outs = [set() for _ in range(2 * m)]
            for i in range(m):
                for t in range(d):
                    u, v = i, m + (i + t) % m
                    if (t < k) ^ (flip and i == 0 and t == k + j):
                        u, v = v, u
                    ins[v].add(u)
                    outs[u].add(v)
            for v in range(2 * m):
                for a in ins[v]:
                    for b in outs[v]:
                        moves[min(a,b),max(a,b)][a < b] += 1
            assert sum(min(pair) for pair in moves.values()) == (2 * j if flip else 0)
            assert sum(a*b for a,b in moves.values()) // 2 == (comb(j + 1, 2) if flip else 0)
            if not flip:
                assert len(moves) == 2 * m * (d - 1)


def last_switch_control():
    # Hoffman–Singleton pentagon/pentagram coordinates, with five groups of each type.
    adj = [0] * 50
    pairs = list(combinations(range(50), 2))
    for u, v in pairs:
        i, a = divmod(u, 5)
        j, b = divmod(v, 5)
        edge = ((a - b) % 5 in ((1, 4) if i < 5 else (2, 3))) if i == j else (
            i < 5 <= j and b == (i * (j-5) + a) % 5)
        if edge:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    degree = 7
    assert all(row.bit_count() == degree for row in adj)

    def neighbors(v):
        bits = adj[v]
        while bits:
            bit = bits & -bits
            yield bit.bit_length() - 1
            bits -= bit

    moves = 0
    for b, c in pairs:
        if not adj[b] & (1 << c):
            continue
        for a in neighbors(b):
            if a == c:
                continue
            for z in neighbors(c):
                if z == b:
                    continue
                rows = adj.copy()
                for u, v in ((a, b), (c, z), (a, c), (b, z)):
                    rows[u] ^= 1 << v
                    rows[v] ^= 1 << u
                square_count = 0
                for u, v in pairs:
                    common = (rows[u] & rows[v]).bit_count()
                    if rows[u] & (1 << v):
                        assert common == 0
                    square_count += common * (common - 1)
                assert square_count == 4 * 2 * (degree - 2)
                books = []
                for u, v in ((a, c), (b, z)):
                    paths = [(x, y) for x in neighbors(u) for y in neighbors(v)
                             if rows[u] & (1 << x) and rows[v] & (1 << y)
                             and x != v and y != u and rows[x] & (1 << y)]
                    interior = {site for xy in paths for site in xy}
                    assert len(paths) == degree - 2 and len(interior) == 2 * len(paths)
                    books.append(interior | {u, v})
                assert books[0].isdisjoint(books[1])
                moves += 1
    assert moves == 6300
    print("Hoffman–Singleton switches", moves, "squares per switch", 2 * (degree - 2))


if __name__ == "__main__":
    petersen_test()
    band_test(7, 25)
    last_switch_control()
    u, n = 2662660000, 3250
    h = 6 * u // n
    lower = prod(u - 6 * j * h for j in range(91)) // (factorial(91) * 4**91)
    assert 10**623 < lower < 10**624
    print("Conditional directed-hexagon mean floor", u // 32)
    print("Conditional 91-hexagon packing weight floor begins", str(lower)[:20],
          "digits", len(str(lower)))
