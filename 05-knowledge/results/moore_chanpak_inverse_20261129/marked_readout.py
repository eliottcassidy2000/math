"""Read the Moore graphs at activity two and reconstruct two tournament witnesses."""
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "moore57_thirteen_20261125"))
from moore_chart import hoffman_edge


def independent_subsets_of_block(block):
    edges = [(1 << i) | (1 << j) for i, j in combinations(range(5), 2)
             if hoffman_edge(5 * block + i, 5 * block + j)]
    return [s for s in range(32) if all(s & e != e for e in edges)]


def hoffman_readout():
    top = independent_subsets_of_block(0)
    bottom = independent_subsets_of_block(5)
    weight = [sum(2 ** s.bit_count() for s in bottom if s & mask == s) for mask in range(32)]
    blocks = []
    for i in range(5):
        options = []
        for s in top:
            blocked = sum(1 << k for k in range(25) if any(hoffman_edge(5 * i + j, 25 + k)
                          for j in range(5) if s & (1 << j)))
            options.append((s.bit_count(), blocked))
        blocks.append(options)
    total = 0
    for choices in product(*blocks):
        occupied, blocked = 0, 0
        for size, fixed in choices:
            occupied += size
            blocked |= fixed
        ways = 2 ** occupied
        for i in range(5):
            ways *= weight[(~blocked >> (5 * i)) & 31]
        total += ways
    return total


def height_of_word(n, word):
    out = [0] * n
    for (u, v), bit in zip(combinations(range(n), 2), word, strict=True):
        if bit == '0':
            u, v = v, u
        out[u] |= 1 << v
    counts = [[0] * n for _ in range(1 << n)]
    for i in range(n):
        counts[1 << i][i] = 1
    for mask, row in enumerate(counts):
        for i, value in enumerate(row):
            if value:
                rest = out[i] & ~mask
                while rest:
                    bit = rest & -rest
                    counts[mask | bit][bit.bit_length() - 1] += value
                    rest -= bit
    return sum(counts[-1])


def apex(v):
    count = 1
    while v:
        v, bit = divmod(v, 2)
        if not bit:
            count += v + v % 2
    return count


if __name__ == '__main__':
    petersen = sum(c << i for i, c in enumerate((1, 10, 30, 30, 5)))
    assert petersen == height_of_word(8, '1111010111100111111101111111') == 461
    hoffman = hoffman_readout()
    u, v = 6, 863199467
    assert hoffman == (u + 1) * (v + 1) + apex(u) * apex(v) == 6733181901
    print("Petersen", petersen, "Hoffman–Singleton", hoffman, "apex readings", apex(u), apex(v))
