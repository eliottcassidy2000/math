"""Hamiltonian multiplicities in the four labelled sheet placements.

Run with python3 -B decimal_joins.py. Uses only the standard library.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod


def tournament(n, backward):
    reverse = set(backward)
    out = [0] * n
    for i, j in combinations(range(n), 2):
        u, v = (j, i) if (i, j) in reverse else (i, j)
        out[u] |= 1 << v
    return out


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def paths(out, root=None):
    """Hamiltonian path DP by initial vertex. For a root also count two paths."""
    n = len(out)
    full = (1 << n) - 1
    starts = [[0] * n for _ in range(full + 1)]
    all_paths = [1]
    for mask in range(1, full + 1):
        for v in bits(mask):
            tail = mask ^ (1 << v)
            starts[mask][v] = (sum(starts[tail][i] for i in bits(out[v] & tail))
                               if tail else 1)
        all_paths.append(sum(starts[mask]))
    if root is None:
        return all_paths[full]
    return all_paths[full], sum(starts[mask][root] * all_paths[full ^ mask]
                                for mask in range(1, full + 1))


def profile(out):
    """Cycles are directed and considered up to rotation only."""
    cycles = []
    for k in range(3, len(out) + 1, 2):
        for vertices in permutations(range(len(out)), k):
            if vertices[0] != min(vertices):
                continue
            if all(out[a] & (1 << b)
                   for a, b in zip(vertices, vertices[1:] + vertices[:1])):
                cycles.append(set(vertices))
    disjoint = sum(u.isdisjoint(v) for u, v in combinations(cycles, 2))
    return len(cycles), disjoint


# Minimum-size realizations for the first four values.
SMALL = {
    1: (1, ()),
    3: (3, ((0, 2),)),
    19: (6, ((0, 3), (0, 5))),
    37: (6, ((0, 5), (1, 4))),
    9: (5, ((0, 4),)),
    11: (5, ((0, 3), (0, 4))),
    13: (5, ((0, 3), (1, 4))),
    27: (6, ((0, 5), (1, 3))),
    41: (6, ((0, 4), (0, 5), (1, 5))),
}

# Nine vertices. Read i<j in lexicographic order; a one means i -> j.
# Each line stores the Hamiltonian count, the root and the orientation.
ROOTS = {
    379: (8, "110111111111111111100110111111111101"),
    397: (7, "111111011111111111111110011110111110"),
    401: (8, "111111011111111110011111111111111101"),
    403: (6, "110011111111111110111110111111101101"),
    409: (6, "111011111111111110011111011101111101"),
    411: (6, "111001111111111110111111011011111101"),
    413: (5, "111011011111111111011111111111110111"),
    419: (3, "111101111101111110011111001111111111"),
    427: (8, "111101111101111111111110111111101101"),
    441: (7, "110011011111111111001111111111111110"),
}


def signs(h):
    return int(h % 4 == 3), int(h % 5 in (2, 3)), int(h % 8 in (3, 5))


def compatible(menu):
    return (sorted(h % 10 for h in menu) == [1, 3, 7, 9] and
            [signs(h) for h in menu] ==
            [(0, 0, 0), (1, 1, 1), (1, 0, 1), (0, 1, 1)])


def walsh(menu):
    a, b, c, d = menu
    return a-b+c-d, a-b-c+d, a+b-c-d


def optimum(k):
    s = (k+1)//2
    t = k//2
    a, c = (9, 11) if s % 2 == 0 else (41, 19)
    b, d = (27, 13) if t % 2 == 0 else (43, 37)
    return (a+40*(s//2), b+40*(t//2), c+40*(s//2), d+40*(t//2))


def check():
    records = []
    for n in range(1, 6):
        order = list(combinations(range(n), 2))
        records.append(max(paths(tournament(n, [order[i] for i in bits(mask)]))
                           for mask in range(1 << len(order))))
    assert records == [1, 1, 3, 5, 15]
    print("Maxima to five vertices", records)
    for h, (n, rev) in SMALL.items():
        out = tournament(n, rev)
        a, b = profile(out)
        assert paths(out) == h == 1 + 2*a + 4*b
        assert signs(h)[2] == ((a + a*(a-1)//2 - b) % 2)
        print("count, order, odd cycles, disjoint pairs", h, n, a, b)

    small = {m for m in product(range(1, 40, 2), repeat=4) if compatible(m)}
    assert len(small) == 4 and all(sum(m) == 60 for m in small)
    for m in sorted(small):
        assert set(m) <= SMALL.keys()
        print("minimum menu, Walsh, absolute product", m, walsh(m), abs(prod(walsh(m))))
    assert min(abs(prod(walsh(m))) for m in small) == 2560
    assert set(optimum(1)) <= SMALL.keys()
    for k in range(41):
        opt = optimum(k)
        assert compatible(opt) and sum(opt) == 60 + 40*k
        score = max(map(abs, walsh(opt)))
        assert score == (20, 36, 28, 20)[k % 4]
        # Independent exhaustive minimization over all four residue lifts.
        best = sum(opt)
        for m in small:
            for a in range(k+1):
                for b in range(k-a+1):
                    for c in range(k-a-b+1):
                        lifts = a, b, c, k-a-b-c
                        w = [x+40*t for x, t in zip(m, lifts)]
                        best = min(best, max(map(abs, walsh(w))))
        assert best == score

    for h, (r, word) in ROOTS.items():
        assert len(word) == 36 and set(word) == {"0", "1"}
        out = tournament(9, [e for e, x in zip(combinations(range(9), 2), word)
                             if x == "0"])
        assert paths(out, r) == (h, 455)
        seen = 1 << r
        for _ in range(8):
            for i in bits(seen):
                seen |= out[i]
        assert seen == 511
    assert {h for k in range(38, 42) for h in optimum(k)} == ROOTS.keys()
    print("Verified ten rooted bases, common response 455, root reaches all")

    # Multiply the relative distributions, rotating the three nonzero labels.
    a, b, c, d = 1, 27, 19, 13
    law = Counter({0: 1})
    for m in [(a, b, c, d), (a, c, d, b), (a, d, b, c)] * 4:
        law = Counter({i: sum(law[i ^ j] * m[j] for j in range(4)) for i in range(4)})
    assert sum(law.values()) == 60**12
    assert [law[0]-law[i] for i in range(1, 4)] == [2560**4] * 3
    print("Twelve slots with cyclically permuted labels", dict(law))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    check()
