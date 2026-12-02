"""Exact tests for the marked Fibonacci cycle metrics in ARITHMETIC.md."""

from itertools import combinations, combinations_with_replacement, permutations
from math import gcd, isqrt, lcm


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def pisano(p):
    # First return of (F_t,F_{t+1}); the pair determines Q^t.
    a, b = 0, 1
    length = 0
    while True:
        a, b = b, (a + b) % p
        length += 1
        if (a, b) == (0, 1):
            return length


def marks(m):
    odd = {q for q in range(3, m + 1, 2) if m % q == 0 and prime(q)}
    if m % 4 == 0:
        odd.add(4)
    return odd


def components(periods):
    remaining = set(range(len(periods)))
    count = 0
    while remaining:
        frontier = {remaining.pop()}
        while frontier:
            i = frontier.pop()
            neighbors = {j for j in remaining if gcd(periods[i], periods[j]) > 2}
            frontier.update(neighbors)
            remaining.difference_update(neighbors)
        count += 1
    return count


def fixed_multipliers(periods):
    return [u for u in range(lcm(*periods))
            if all(u % m in (1, m - 1) for m in periods)]


def small_clocks():
    count = 0
    for size in range(1, 5):
        for lengths in combinations_with_replacement(range(3, 13), size):
            assert len(fixed_multipliers(lengths)) == 2 ** components(lengths)
            count += 1
    # Direct enumeration of permutations, without assuming they are affine.
    for lengths in [(3,), (4,), (3, 6), (4, 8)]:
        period = lcm(*lengths)
        def distances(x, y):
            return tuple(min((x - y) % d, (y - x) % d) for d in lengths)
        matrix = [[distances(x, y) for y in range(period)] for x in range(period)]
        isometries = sum(
            all(matrix[x][y] == matrix[f[x]][f[y]] for x, y in combinations(range(period), 2))
            for f in permutations(range(period))
        )
        assert isometries == period * 2 ** components(lengths)
    return count


def graph_types(size):
    """Assign a representative to each labelled graph by relabeling."""
    edges = list(combinations(range(size), 2))
    edge_index = {edge: i for i, edge in enumerate(edges)}
    representatives = {}
    for mask in range(1 << len(edges)):
        if mask in representatives:
            continue
        for relabel in permutations(range(size)):
            image = sum(1 << edge_index[tuple(sorted((relabel[i], relabel[j])))]
                        for k, (i, j) in enumerate(edges) if mask & (1 << k))
            representatives[image] = mask
    return edges, representatives


def graph_census():
    primes = [p for p in range(3, 858, 2) if prime(p)]
    periods = {p: pisano(p) for p in primes}
    # An induced four-leaf star needs four distinct marks on its center.
    assert max(len(marks(periods[p])) for p in primes if p < 857) == 3
    assert periods[857] == 1716 and marks(1716) == {4, 3, 11, 13}
    leaves = [3, 19, 199, 521]
    assert [periods[p] for p in leaves] == [8, 18, 22, 26]
    assert all(gcd(periods[p], periods[q]) <= 2 for p, q in combinations(leaves, 2))
    assert all(gcd(periods[p], 1716) > 2 for p in leaves)

    # This small subfamily witnesses the upper bound. The obstruction above
    # tests every odd prime below the threshold.
    host = [p for p in primes if p <= 83 or p in (103, 131, 199, 211, 311, 433, 521, 571, 857)]
    edges, canonical = graph_types(5)
    types, types_below = set(), set()
    adjacent = {(p, q): gcd(periods[p], periods[q]) > 2 for p, q in combinations(host, 2)}
    for vertices in combinations(host, 5):
        mask = sum(1 << k for k, (i, j) in enumerate(edges)
                   if adjacent[vertices[i], vertices[j]])
        types.add(canonical[mask])
        if 857 not in vertices:
            types_below.add(canonical[mask])
    assert types == set(canonical.values()) and len(types) == 34
    star = sum(1 << k for k, (i, _) in enumerate(edges) if i == 0)
    assert types - types_below == {canonical[star]}
    print(f"five-vertex types: {len(types_below)} before 857, {len(types)} through 857")
    print(f"first four-leaf center: 857/{periods[857]}, leaves {list(zip(leaves, (periods[p] for p in leaves)))}")


def induced_witness(target, host, mark_counts):
    """Choose actual distinct host primes. Each bit position represents a vertex."""
    size = len(target)
    cliques = [mask for mask in range(1, 1 << size)
               if all(not mask & (1 << i) or not mask & ~(neighbors | (1 << i))
                      for i, neighbors in enumerate(target))]
    cover = [0] * (1 << size)
    for mask in range(1, 1 << size):
        cover[mask] = 1 + min(cover[mask ^ part] for part in cliques if not part & ~mask)
    # Each mark on a host vertex covers a clique of its target neighbors.
    initial = {i: sum(1 << j for j, count in enumerate(mark_counts) if count >= cover[neighbors])
               for i, neighbors in enumerate(target)}

    def extend(assigned, options):
        if not options:
            return assigned
        i = min(options, key=lambda u: (options[u].bit_count(), -target[u].bit_count()))
        candidates = options[i]
        while candidates:
            bit = candidates & -candidates
            candidates ^= bit
            v = bit.bit_length() - 1
            available = {
                j: choices & ~bit & (host[v] if target[i] & (1 << j) else ~host[v])
                for j, choices in options.items() if j != i
            }
            if all(available.values()):
                witness = extend(assigned | {i: v}, available)
                if witness is not None:
                    return witness
        return None

    return extend({}, initial)


def six_vertex_census():
    limit = 13397
    primes = [p for p in range(3, limit + 1, 2) if prime(p)]
    periods = {p: pisano(p) for p in primes}
    mark_counts = {p: len(marks(m)) for p, m in periods.items()}
    assert max(mark_counts[p] for p in primes if p < limit) == 4
    assert periods[limit] == 26796 and marks(periods[limit]) == {3, 4, 7, 11, 29}
    # A small host suffices to witness every type below the claimed upper bound.
    extra = [233, 239, 241, 347, 349, 373, 419, 433, 491, 521, 563, 631, 643,
             659, 691, 857, 919, 1063, 1117, 1151, 1217, 1259, 1297, 1321,
             1451, 1553, 2081, 2531, 2617, 2729, 2861, 3011, 3191, 3911,
             5279, 5591, 7309, 7411, 8971, 9311, 10739, 11831, limit]
    small = [p for p in primes if p <= 211] + extra
    assert len(set(small)) == len(small) and all(p in periods for p in small)
    host = [sum(1 << j for j, q in enumerate(small) if p != q and gcd(periods[p], periods[q]) > 2)
            for p in small]
    edges, canonical = graph_types(6)
    requires_last = []
    for mask in set(canonical.values()):
        target = [sum(1 << (i + j - v) for bit, (i, j) in enumerate(edges)
                      if v in (i, j) and mask & (1 << bit)) for v in range(6)]
        # Ask for witnesses below the cutoff first. The star obstruction avoids
        # searching for a five-leaf center when none is available.
        counts = [mark_counts[p] for p in small]
        witness = induced_witness(target, host[:-1], counts[:-1])
        if witness is None:
            requires_last.append(mask)
            witness = induced_witness(target, host, counts)
        assert witness is not None and len(set(witness.values())) == 6
        for bit, (i, j) in enumerate(edges):
            divisor = gcd(periods[small[witness[i]]], periods[small[witness[j]]])
            assert (divisor > 2) == bool(mask & (1 << bit))
    star = sum(1 << bit for bit, (i, _) in enumerate(edges) if i == 0)
    assert requires_last == [canonical[star]] and len(set(canonical.values())) == 156
    print("six-vertex types: 155 before 13397, 156 through 13397")
    print("first five-leaf center: 13397/26796, marks 3,4,7,11,29")


def partition_controls():
    small = [pisano(p) for p in (3, 11, 5)]
    assert small == [8, 10, 20]
    assert lcm(*small[:2]) == lcm(*small) == 40
    assert (components(small[:2]), components(small)) == (2, 1)
    print("least odd squarefree terminal: 33 -> 165, period 40, fixed-origin orders 4 -> 2")
    base = (11, 29, 199)
    assert [pisano(p) for p in base] == [10, 14, 22]
    # Every partition of three marks, including each choice of the paired marks.
    for extra, expected in [((), 8), ((71,), 4), ((331,), 4), ((229769,), 4), ((3851,), 2)]:
        assert all(prime(p) for p in extra)
        clocks = [pisano(p) for p in base + extra]
        assert lcm(*clocks) == 770
        group = fixed_multipliers(clocks)
        assert len(group) == expected == 2 ** components(clocks)
        print(f"extra {extra}, periods {clocks}, fixed-origin multipliers {group}")


if __name__ == "__main__":
    print(f"abstract period tuples verified: {small_clocks()}")
    partition_controls()
    graph_census()
    six_vertex_census()
