"""A prime realization of the 19-vertex join with the Ogg character rows pinned."""
from collections import Counter
from math import isqrt

from ogg_edges import EDGES, POINTS, PRIMES, enumerate_maps
from petersen_support import WITNESS, wedges

BANK = (1019, 1303, 2659, 5303, 38611, 64231, 111031, 183263, 307019, 860399,
        926507, 976127, 1456703, 1644451, 1749191, 1826003, 2451947, 3502511, 14648663)


def path_count(rows):
    n = len(rows)
    dp = [[0] * n for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = 1
    for used, counts in enumerate(dp):
        for i, ways in enumerate(counts):
            if ways:
                next_bits = rows[i] & ~used
                while next_bits:
                    bit = next_bits & -next_bits
                    dp[used | bit][bit.bit_length() - 1] += ways
                    next_bits ^= bit
    return sum(dp[-1])


def prime_witness():
    assert len(set(BANK)) == 19
    for p in BANK:
        assert p % 4 == 3 and all(p % d for d in range(3, isqrt(p) + 1, 2))
    for original, p in zip(PRIMES, BANK):
        for q in POINTS:
            assert (pow(q, (p - 1) // 2, p) == 1) == (pow(q, (original - 1) // 2, original) == 1)
    expected = list(WITNESS)
    for _ in range(3):
        n = len(expected)
        expected = [row | (7 << n) for row in expected] + [1 << (n + 1), 1 << (n + 2), 1 << n]
    rows = [sum(1 << j for j, q in enumerate(BANK) if pow(p, (q - 1) // 2, q) == 1)
            for p in BANK]
    assert rows == expected
    assert path_count([row & 1023 for row in rows[:10]]) == 13_963
    return 13_963 * 3 ** 3


if __name__ == '__main__':
    print('Ordinary path count in the prime join:', prime_witness())
    scores = Counter()
    for edges, minority, positive in enumerate_maps():
        labels = tuple(edges.index(e) for e in EDGES)
        w = wedges(WITNESS, labels)
        scores[w[0]] += 1
        if (minority, positive) == (7, 7):
            assert w == (8, 10)
    assert max(scores) == 15 and scores[15] == 5
    print('Cyclic wedge counts across the 528 arithmetic assignments:', sorted(scores.items()))
