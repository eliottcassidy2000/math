"""Exact H=23 neighbourhoods. Run with Python 3, also under -O."""
from collections import Counter
from functools import lru_cache
from itertools import permutations
from math import comb


def require(condition, message):
    if not condition:
        raise ValueError(message)


def bit(i, j):
    if i > j:
        i, j = j, i
    return comb(j, 2) + i


def beats(code, i, j):
    return ((code >> bit(i, j)) & 1) == int(i > j)


def induced(code, vertices):
    return sum(1 << bit(i, j) for j, v in enumerate(vertices)
               for i, u in enumerate(vertices[:j]) if beats(code, v, u))


def orbit(n, code):
    return {induced(code, vertices) for vertices in permutations(range(n))}


@lru_cache(maxsize=None)
def height(n, code):
    """Count all spanning directed paths by their vertex subset and endpoint."""
    predecessors = [sum(1 << v for v in range(n) if v != w and beats(code, v, w))
                    for w in range(n)]
    table = [[0] * n for _ in range(1 << n)]
    for v in range(n):
        table[1 << v][v] = 1
    for subset in range(1, 1 << n):
        for last in range(n):
            if not subset & (1 << last):
                continue
            before = subset ^ (1 << last)
            options = before & predecessors[last]
            while options:
                step = options & -options
                table[subset][last] += table[before][step.bit_length() - 1]
                options ^= step
    return sum(table[-1])


def add(n, code, wins):
    return code + (wins << comb(n, 2))


def extensions(n, code):
    return [height(n + 1, add(n, code, wins)) for wins in range(1 << n)]


def flips(n, code):
    return [height(n, code ^ (1 << e)) for e in range(comb(n, 2))]


def reps(n):
    remaining = set(range(1 << comb(n, 2)))
    while remaining:
        code = min(remaining)
        copies = orbit(n, code)
        remaining -= copies
        yield code, len(copies)


def paths(n, code):
    return {p for p in permutations(range(n))
            if all(beats(code, i, j) for i, j in zip(p, p[1:]))}


def check_move(codes, n, expected):
    actual = [paths(n, c) for c in codes]
    require([len(p) for p in actual] == expected, 'literal Hamiltonian path counts')
    require([height(n, c) for c in codes] == expected, 'subset recurrence')
    return actual


def census():
    all_six = list(reps(6))
    require(len(all_six) == 56 and sum(s for _, s in all_six) == 32768,
            'full order-six orbit mass')
    require(max(height(5, c) for c, _ in reps(5)) == 15, 'order-five maximum')
    require(max(height(6, c) for c, _ in all_six) == 45, 'order-six maximum')
    seeds = [(c, s) for c, s in all_six if height(6, c) == 23]
    require(seeds == [(c, 720) for c in (1041, 1088, 1096, 1155)], 'H=23 seeds')
    patterns = (105, 109, 121, 123, 125, 127)
    for code, _ in seeds:
        hist = Counter(extensions(6, code))
        expected = ((1, 4, 2, 2, 0, 0) if code in (1088, 1096)
                    else (0, 2, 0, 1, 0, 0))
        require(tuple(hist[x] for x in patterns) == expected, 'six targets')
    for c, d in ((1041, 1155), (1088, 1096)):
        require(min(orbit(6, c ^ ((1 << 15) - 1))) == d, 'converse classes')
    code = 1088
    require([height(5, induced(code, [i for i in range(6) if i != x]))
             for x in range(6)] == [1, 11, 11, 11, 9, 9], 'six deletions')
    require(flips(6, code) == [11,19,23,23,33,23,17,37,29,19,9,41,33,25,23],
            'fifteen neutral flips')
    print('H=23 representatives', seeds)
    print('Seed 1088 extension histogram', sorted(Counter(extensions(6, code)).items()))

    # Every order-seven tournament is an extension of some representative above.
    board125 = {add(6, c, z) for c, _ in all_six
                for z, h in enumerate(extensions(6, c)) if h == 125}
    representative = min(board125)
    require(board125 <= orbit(7, representative), 'unique class of height 125')
    deck = set(flips(7, representative))
    require(123 not in deck and 127 not in deck, 'impossible seven-vertex midpoint pair')
    print('Order-seven H=125 representative, neutral flip values', representative, sorted(deck))


def faces():
    seed = 1088
    # A seven-vertex square of commuting moves.
    q = add(6, seed, 26)
    a, b = bit(2, 6), bit(0, 3)
    bar = check_move([q ^ (1 << a), q, q ^ (1 << a) ^ (1 << b), q ^ (1 << b)],
                     7, [105, 109, 123, 121])
    require(len(bar[0] & bar[1]) == 79, 'common paths on 105 to 109')
    # The same seed reaches a fork whose two fair flip means are 124 and 126.
    t = add(6, seed, 44)
    q = add(7, t, 125)
    a, b = bit(3, 5), bit(0, 6)
    require(height(7, t) == 77, 'intermediate extension')
    boards = check_move([q, q ^ (1 << a), q ^ (1 << b), q ^ (1 << a) ^ (1 << b)],
                        8, [125, 123, 127, 133])
    require(len(boards[0] & boards[1]) == 87 and len(boards[0] & boards[2]) == 113,
            'path overlaps on the two fair flips')
    require(len(paths(6, seed)) == 23, 'original seed')
    print('Verified the 105,109,123,121 square and 125,123,127,133 square by permutations.')


if __name__ == '__main__':
    census()
    faces()
