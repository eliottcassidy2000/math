"""Exact certificates for F1.md. Standard library, no generated files."""

from functools import cache
from array import array
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, isqrt, lcm, prod


def require(condition):
    if not condition:
        raise AssertionError("certificate failed")


def grassmann(m, d, q):
    if d > m:
        return 0
    if q == 1:
        return comb(m, d)
    numerator = prod(q ** (m - i) - 1 for i in range(d))
    denominator = prod(q ** (d - i) - 1 for i in range(d))
    return numerator // denominator


def boolean_gain(n, d, q):
    return sum((-1) ** (d - j) * comb(d, j) * grassmann(n + j, d, q)
               for j in range(d + 1))


@cache
def grassmann_jet(m, d):
    """Value and first derivative at 1 via the Gaussian Pascal recurrence."""
    if d == 0:
        return 1, 0
    if d > m:
        return 0, 0
    value, slope = grassmann_jet(m-1, d)
    tail, tail_slope = grassmann_jet(m-1, d-1)
    return value + tail, slope + tail_slope + (m-d)*tail


def support_strata(n, d, q):
    strata = []
    for r in range(max(0, d - n), d + 1):
        full_support = sum(
            (-1) ** (d - j) * comb(d, j) * grassmann(j, r, q)
            for j in range(d + 1))
        count = full_support * grassmann(n, d - r, q) * q ** (r * (n - d + r))
        strata.append((r, count))
    return strata


def binary_subspaces(m, d):
    """Yield the unique reduced row-echelon basis of every binary d-plane."""
    for pivots in combinations(range(m), d):
        free = [(i, c) for i, p in enumerate(pivots)
                for c in range(p + 1, m) if c not in pivots]
        for bits in range(1 << len(free)):
            basis = [1 << p for p in pivots]
            for j, (i, c) in enumerate(free):
                if bits >> j & 1:
                    basis[i] |= 1 << c
            yield basis


def gaussian_checks():
    for d in range(1, 5):
        for steps in product((1, 2, 3), repeat=d):
            for n in range(5):
                total, derivative = 0, 0
                for mask in range(1 << d):
                    shift = sum(a for i, a in enumerate(steps) if mask >> i & 1)
                    sign = (-1) ** (d-mask.bit_count())
                    value, slope = grassmann_jet(n+shift, d)
                    total += sign * value
                    derivative += sign * slope
                require(total == prod(steps))
                require(4*derivative == total*d*(d+1)*(2*n+sum(steps)-d))
        for q in (2, 3, 4, 5):
            require(grassmann(2*d, d, q) == (q**d + 1) * grassmann(2*d-1, d, q))
            for n in range(11):
                strata = dict(support_strata(n, d, q))
                require(sum(strata.values()) == boolean_gain(n, d, q))
                require(strata[d] == q ** (d * n))
                require(boolean_gain(n+1, d, q) > boolean_gain(n, d, q))
                require(boolean_gain(n, d, 1) == 1)

    # Independent RREF census of the two inclusion-exclusion predicates.
    for n in range(4):
        for d in range(1, 4):
            counts = {}
            for basis in binary_subspaces(n+d, d):
                span = {0}
                occupied = 0
                for row in basis:
                    projection = row >> n
                    occupied |= projection
                    span |= {x ^ projection for x in span}
                if occupied == (1 << d) - 1:
                    rank = len(span).bit_length() - 1
                    counts[rank] = counts.get(rank, 0) + 1
            require(counts == {r: c for r, c in support_strata(n, d, 2) if c})

    # Padding with an ambient dimension < d represents an empty row.
    for q, d, top in ((2, 2, 10), (2, 3, 10), (3, 1, 12)):
        values = [0] + [grassmann(m, d, q) for m in range(d, top + 1)]
        profiles = list(combinations_with_replacement(values, q**d))
        require(len(profiles) == len({sum(profile) for profile in profiles}))

    old = (6, 8, 8, 8)
    new = (7, 7, 7, 9)
    for q, totals in ((1, (188, 189)), (2, (292860, 823468))):
        require(tuple(sum(grassmann(m, 3, q) for m in profile)
                      for profile in (old, new)) == totals)
    require(dict(support_strata(6, 3, 2)) == {0: 0, 1: 10416, 2: 258048, 3: 262144})
    print("F2 endpoint totals 292860 and 823468, projection strata 10416, 258048, 262144")


def rotor_checks():
    edges = list(combinations(range(5), 2))
    results = []
    for reverse in ({(0, 3), (0, 4)}, {(0, 1), (0, 4), (1, 3)}):
        arcs = {(v, u) if (u, v) in reverse else (u, v) for u, v in edges}
        degrees = tuple(sum(u == i for u, v in arcs) for i in range(5))
        paths = sum(all(edge in arcs for edge in zip(path, path[1:]))
                    for path in permutations(range(5)))
        results.append((degrees, paths))
    require(results == [((2, 3, 2, 2, 1), 11), ((2, 3, 2, 2, 1), 13)])
    print("Equal labelled degrees at 5 vertices, path counts 11 and 13")
    pairs = [
        ((8, 5, 9, 210, 39, 15, 55, 119), (64, 5, 129, 23, 39, 15, 62, 123)),
        ((2, 48, 11, 19, 197, 29, 47, 111), (64, 129, 11, 19, 39, 15, 62, 125)),
    ]
    counts = []
    for left, right in pairs:
        require(tuple(map(int.bit_count, left)) == tuple(map(int.bit_count, right)))
        for board in (left, right):
            for i, j in combinations(range(8), 2):
                require(((board[i] >> j) ^ (board[j] >> i)) & 1)
            require(all(not (row >> i & 1) for i, row in enumerate(board)))
            count = sum(all(board[i] >> j & 1 for i, j in zip(path, path[1:]))
                        for path in permutations(range(8)))
            counts.append(count)
    require(counts == [97, 291, 153, 357])
    require(counts[1] * counts[3] == 7 * counts[0] * counts[2])
    print("Equal labelled degrees at 16 vertices, path counts 14841 and 103887")


def hamilton_count(board):
    """Count paths by their first vertex and exact vertex set."""
    size = 1 << len(board)
    dp = [array("Q", [0]) * size for _ in board]
    for i in range(len(board)):
        dp[i][1 << i] = 1
    for mask in range(1, size):
        vertices = mask
        while vertices:
            bit = vertices & -vertices
            vertices ^= bit
            i = bit.bit_length() - 1
            rest = mask ^ bit
            successors = board[i] & rest
            ways = 0
            while successors:
                next_bit = successors & -successors
                successors ^= next_bit
                ways += dp[next_bit.bit_length()-1][rest]
            if rest:
                dp[i][mask] = ways
    return sum(table[-1] for table in dp)


def strong(board):
    def reach(start):
        reached = 1 << start
        while True:
            new = reached
            for i, neighbors in enumerate(board):
                if (reached >> i) & 1:
                    new |= neighbors
            if new == reached:
                return reached
            reached = new
    return all(reach(i) == (1 << len(board)) - 1 for i in range(len(board)))


def check_rotor_word(board, degrees, triangles, cycles, expected):
    for i, j in combinations(range(16), 2):
        require(((board[i] >> j) ^ (board[j] >> i)) & 1)
    require(all(not (row >> i & 1) for i, row in enumerate(board)))
    require(comb(16, 3) - sum(comb(d, 2) for d in degrees) == triangles)
    counts = []
    for cycle in [(), *cycles]:
        for a, b in zip(cycle, cycle[1:] + cycle[:1]):
            require((board[a] >> b) & 1)
            board[a] ^= 1 << b
            board[b] ^= 1 << a
        require(tuple(map(int.bit_count, board)) == degrees and strong(board))
        counts.append(hamilton_count(board))
    require(counts == expected)
    require(all(counts[0] % d for d in range(2, isqrt(counts[0]) + 1)))
    require(counts[-1] == 7*counts[0])
    print("Strong 16-vertex prime sector", counts, "with", triangles, "triangles throughout")


FERMAT_BOARD = (65314, 65304, 57123, 65301, 65317, 65482, 65311, 65375,
                8192, 8448, 2816, 8960, 3840, 54276, 7936, 24320)
FERMAT_CYCLES = ((2, 5, 6, 3), (2, 11, 13), (8, 13, 15))


def prime_sector_checks():
    check_rotor_word(
        [65312, 65285, 63265, 65303, 65319, 65482, 65311, 65375,
         2048, 2304, 2816, 57348, 3840, 5888, 14080, 30464],
        (9, 10, 9, 12, 12, 12, 13, 14, 1, 2, 3, 4, 4, 4, 5, 6), 29,
        [(4, 2, 5, 7, 3), (9, 8, 11, 15), (10, 9, 11, 13), (10, 11, 14)],
        [26927, 52505, 129661, 164481, 188489])
    check_rotor_word(
        list(FERMAT_BOARD),
        (10, 10, 10, 11, 11, 12, 13, 14, 1, 2, 3, 3, 4, 5, 5, 6), 32,
        FERMAT_CYCLES,
        [65537, 85985, 261657, 458759])


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            leading = row.bit_length()
            if leading not in pivots:
                pivots[leading] = row
                break
            row ^= pivots[leading]
    return len(pivots)


def fermat_entropy_checks():
    boards = []
    for mask in range(8):
        board = list(FERMAT_BOARD)
        for i, cycle in enumerate(FERMAT_CYCLES):
            if mask >> i & 1:
                for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                    require(board[a] >> b & 1)
                    board[a] ^= 1 << b
                    board[b] ^= 1 << a
        boards.append(board)
    require([hamilton_count(board) for board in boards] ==
            [65537, 85985, 194281, 261657, 210721, 277377, 342239, 458759])

    def signature(sites, prefix=False, suffix=False):
        mask = sum(1 << i for i in sites)
        rest = 65535 ^ mask
        outside = [i for i in range(16) if rest >> i & 1]
        extra_column = 65536 if suffix else 0
        extra_rows = [mask] if prefix else []
        return tuple(binary_rank((board[i] & rest) | extra_column for i in sites)
                     + binary_rank([board[i] & mask for i in outside] + extra_rows)
                     for board in boards)

    first = signature((0, 2, 10, 11))
    second = signature((0, 2, 8, 9))
    require(first == (6, 8, 4, 6, 6, 8, 4, 6))
    require(second == (5, 6, 6, 6, 7, 8, 8, 8))
    require(len(set(zip(first, second))) == 8)
    require(signature((0, 2, 8, 9, 11)) == (5, 6, 5, 7, 7, 8, 7, 9))
    for prefix, suffix in product((False, True), repeat=2):
        require(signature((0, 2, 10, 11), prefix, suffix) == first)
        weight = signature((6, 7, 8, 9, 11), prefix, suffix)
        require(weight == tuple(4 + 2*mask.bit_count() for mask in range(8)))
        require(len(set(zip(first, weight))) == 8)
    cuts = 0
    for size in range(1, 9):
        for sites in combinations(range(16), size):
            if size == 8 and sites[0] != 0:
                continue
            values = signature(sites)
            require(len(set(values)) < 8)
            if size < 5:
                require(values.count(values[-1]) > 1)
            cuts += 1
    require(cuts == 32767)
    print("Fermat triple of cycles: two-cut decoder is optimal across 32767 cuts")


# Repository version, in its first-eligible order.
RULES = ((17, 91), (78, 85), (19, 51), (23, 38), (29, 33), (77, 29),
         (95, 23), (77, 19), (1, 17), (11, 13), (13, 11), (15, 2),
         (1, 7), (55, 1))


def parents(y):
    result = {}
    for i, (a, b) in enumerate(RULES):
        if y % a:
            continue
        x = y // a * b
        if all(x % d for _, d in RULES[:i]):
            result[i+1] = x
    return result


def primegame_checks():
    candidates = {1}
    for a, _ in RULES:
        candidates |= {lcm(v, a) for v in candidates}
    all_parents = {y: parents(y) for y in candidates}
    maxima = sorted(y for y, p in all_parents.items() if len(p) == 4)
    require(len(candidates) == 368 and max(map(len, all_parents.values())) == 4)
    require(maxima == [1309, 24871, 572033, 975821, 16588957])
    require(all_parents[1309] == {1: 7007, 6: 493, 8: 323, 9: 22253})

    conflict = set()
    for i, j in combinations(range(1, 15), 2):
        y = lcm(RULES[i-1][0], RULES[j-1][0])
        if {i, j} <= parents(y).keys():
            conflict.add((i, j))
    require(len(conflict) == 34)
    require(set(combinations((1, 2, 3, 4, 6), 2)) <= conflict)
    colors = ((6, 10, 13), (1, 5, 11, 12, 14), (2, 8), (3, 7, 9), (4,))
    require(sorted(i for color in colors for i in color) == list(range(1, 15)))
    require(all(pair not in conflict for color in colors for pair in combinations(color, 2)))
    print("PRIMEGAME 368 LCMs, max 4 parents, least output 1309, 5 fixed tags")


if __name__ == "__main__":
    gaussian_checks()
    rotor_checks()
    prime_sector_checks()
    fermat_entropy_checks()
    primegame_checks()
