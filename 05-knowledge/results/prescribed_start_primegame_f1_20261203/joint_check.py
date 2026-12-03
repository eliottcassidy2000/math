"""Independent certificates for synchronized Pollock and Hamiltonian steps."""
from itertools import combinations, permutations
from math import comb


# (core order, upper triangle, donor/transit/receiver paths, tail order, pin index).
# The pin is the tail vertex with the specified index 1 + outdegree.
CERTIFICATES = {
    233: (8, '1101111111001111111100111111', ((4, 6, 7), (3, 0, 5)), 2, 2),
    377: (9, '111000111111111110111111111101111110', ((3, 5, 6), (2, 4, 0)), 1, 1),
    1631: (9, '111100111111011111100111011111110111', ((3, 4, 8), (2, 5, 6)), 6, 6),
}


def read_word(n, word):
    rows = [0] * n
    for bit, (i, j) in zip(word, combinations(range(n), 2), strict=True):
        u, v = (i, j) if bit == '1' else (j, i)
        rows[u] |= 1 << v
    return rows


def after_flips(rows, arcs):
    result = list(rows)
    for u, v in arcs:
        assert rows[u] >> v & 1
        result[u] ^= 1 << v
        result[v] ^= 1 << u
    return result


def height(rows):
    total = 0
    for order in permutations(range(len(rows))):
        if all(rows[i] >> j & 1 for i, j in zip(order, order[1:])):
            total += 1
    return total


def subset_height(rows):
    n = len(rows)
    # Backward recurrence from the last vertex. Rows contain outgoing neighbors.
    dp = [[0]*n for _ in range(1 << n)]
    for mask in range(1, 1 << n):
        for v in range(n):
            if mask & (1 << v):
                rest = mask ^ (1 << v)
                dp[mask][v] = (sum(dp[rest][i] for i in range(n)
                                    if rest >> i & 1 and rows[i] >> v & 1)
                               if rest else 1)
    return sum(dp[-1])


def triangles(rows):
    return sum((rows[a] >> b & 1) == (rows[b] >> c & 1) == (rows[c] >> a & 1)
               for a, b, c in combinations(range(len(rows)), 3))


def check(h, cert):
    n, word, routes, t, w = cert
    rows = read_word(n, word)
    arcs = [edge for route in routes for edge in zip(route, route[1:])]
    marks = [v for donor, _, receiver in routes for v in (donor, receiver)]
    def score(state):
        indices = sorted([state[i].bit_count() + 1 + t for i in marks] + [w])
        return indices, sum(comb(x+1, 3) for x in indices)
    target = after_flips(rows, arcs)
    assert (height(rows), height(target)) == (h, h+2)
    assert triangles(rows) == triangles(target)
    assert score(rows)[1] * 2 + 1 == h and score(target)[1] * 2 + 1 == h+2
    # Every partial switch lives on the same board. All lower-chain arcs are fixed.
    corners = []
    for mask in range(16):
        corner = after_flips(rows, [edge for i, edge in enumerate(arcs) if mask >> i & 1])
        corners.append(subset_height(corner))
    assert (corners[0], corners[-1]) == (h, h+2)
    if h == 1631:
        # Same four marks and the same labelled six-vertex restriction.
        first = (2, 3, 8, 6, 0, 4)
        second = (2, 3, 8, 6, 1, 4)
        def restriction(order):
            return tuple(rows[order[i]] >> order[j] & 1 for i, j in combinations(range(6), 2))
        def route_height(order):
            d, u, low, e, v, gain = order
            return subset_height(after_flips(rows, ((d,u),(u,low),(e,v),(v,gain))))
        assert restriction(first) == restriction(second)
        assert (route_height(first), route_height(second)) == (1893, 1805)
    print(h, 'order', n+t, 'rows', score(rows), 'to', score(target),
          'triangles', triangles(rows), 'corner counts', corners)


if __name__ == '__main__':
    for start, certificate in CERTIFICATES.items():
        check(start, certificate)
