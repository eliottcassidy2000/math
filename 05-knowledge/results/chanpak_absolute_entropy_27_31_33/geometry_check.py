"""Exact combinatorial checks for entropy recovery. Standard-library Python 3."""
from itertools import combinations, permutations
from math import comb


def require(condition, message):
    if not condition:
        raise ValueError(message)


def binary_rank(rows):
    basis = {}
    for v in rows:
        while v:
            k = v.bit_length()
            if k in basis:
                v ^= basis[k]
            else:
                basis[k] = v
                break
    return len(basis)


def cut_entropy(rows, inside):
    whole = (1 << len(rows)) - 1
    return sum(binary_rank([row & (whole ^ side) for i, row in enumerate(rows)
                            if side >> i & 1]) for side in (inside, whole ^ inside))


def model(n):
    edges = list(combinations(range(n), 2))
    edge_id = {e: i for i, e in enumerate(edges)}

    def endpoint(i, j):
        return edge_id[min(i,j), max(i,j)], int(i > j)

    def pattern(triple):
        result = []
        for v in triple:
            u, w = (j for j in triple if j != v)
            e, p = endpoint(v, u)
            f, q = endpoint(v, w)
            result.append(((1 << e) | (1 << f), p ^ q))
        return result

    def constraints(path):
        req = used = 0
        for v, w in zip(path, path[1:]):
            e, sign = endpoint(v, w)
            used |= 1 << e
            req |= (1-sign) << e
        return req, used

    return edges, pattern, constraints


def readout(mask, rules):
    return tuple(1 + (((mask & query).bit_count() & 1) ^ flip)
                 for query, flip in rules)


def profile_code(mask, rules):
    # The first two binary outcomes of each triple determine the third.
    code = 0
    for triple in rules:
        for q, b in triple[:2]:
            code = (code << 1) | (((mask & q).bit_count() & 1) ^ b)
    return code


def exact_census(n, probes):
    edges, pattern, constraints = model(n)
    m = len(edges)
    full = (1 << m) - 1
    triples = list(combinations(range(n), 3))
    rules = [pattern(t) for t in triples]
    chosen = [pattern(t) for t in probes]
    heights = [0] * (1 << m)
    for path in permutations(range(n)):
        req, occupied = constraints(path)
        free = full ^ occupied
        sub = free
        while True:
            heights[req | sub] += 1
            if sub == 0:
                break
            sub = (sub - 1) & free

    full_codes = set()
    scalar_heights = {}
    shortest = len(triples) + 1
    reference = [readout(0, rule) for rule in rules]
    for mask in range(1 << m):
        reads = [readout(mask, rule) for rule in rules]
        full_codes.add(profile_code(mask, chosen))
        scalar = sum(int(a == (2, 2, 2)) << i for i, a in enumerate(reads))
        h = scalar_heights.setdefault(scalar, heights[mask])
        require(h == heights[mask], "Scalar triple deck failed to determine H")
        if mask not in (0, full):
            dist = sum(a != b for a, b in zip(reads, reference))
            flips = sum(sum(u != v for u, v in zip(a, b)) for a, b in zip(reads, reference))
            degrees = [0] * n
            for i, (u, v) in enumerate(edges):
                if mask >> i & 1:
                    degrees[u] += 1
                    degrees[v] += 1
            require(flips == 2*dist == sum(d*(n-1-d) for d in degrees), "Distance identity")
            shortest = min(shortest, dist)
    require(shortest == n-2 and len(full_codes) == 1 << (m-1), "Coverage or distance")
    print(f"n={n}: all {1<<m} labeled tournaments, {len(probes)} triple settings, "
          f"{len(full_codes)} converse pairs, {len(scalar_heights)} scalar decks, distance {shortest}.")
    return heights


def main():
    cover6 = [(0,1,2), (0,1,3), (0,1,4), (0,2,5), (1,3,5), (2,4,5), (2,3,4)]
    require(len(cover6) == (comb(6, 2) // 2), "Optimal six-site cover size")
    heights = exact_census(6, cover6)
    a = (32,29,17,5,9,30)
    b = (28,33,18,6,10,29)
    require(all(cut_entropy(a, s) == cut_entropy(b, s) for s in range(1, 63)), "Old cut collision")
    edges, pattern, _ = model(6)
    masks = [sum((rows[i] >> j & 1) << k for k, (i, j) in enumerate(edges)) for rows in (a, b)]
    require([heights[m] for m in masks] == [27, 33], "Collision heights")
    require([readout(m, pattern((0,1,2))) for m in masks] == [(1,1,2), (2,2,2)],
            "Conditioned triple must distinguish the raw-cut collision")
    for n in range(3, 6):
        exact_census(n, list(combinations(range(n), 3)))


if __name__ == "__main__":
    main()
