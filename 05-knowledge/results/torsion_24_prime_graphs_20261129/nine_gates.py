"""One-arc changes between the two five-site nines and inverse rooted words."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "merged_metagraph_black_quotient_bridges_20261020"))
from census import schema, tournament


@lru_cache(maxsize=256)
def registers(rows):
    """At each root return (Hamilton count, ending, ordered split, deletion)."""
    n = len(rows)
    full = (1 << n) - 1
    ending = [[0] * n for _ in range(full + 1)]
    starting = [[0] * n for _ in range(full + 1)]
    for vertex in range(n):
        ending[1 << vertex][vertex] = starting[1 << vertex][vertex] = 1
    for mask in range(1, full + 1):
        for i in range(n):
            if mask & (1 << i):
                for j in range(n):
                    if mask & rows[i] & (1 << j):
                        ending[mask][j] += ending[mask ^ (1 << j)][i]
                        starting[mask][i] += starting[mask ^ (1 << i)][j]
    heights = [sum(row) for row in ending]
    heights[0] = 1
    return tuple((heights[full], ending[full][r],
                  sum(heights[full ^ s] * starting[s][r] for s in range(1, full + 1)),
                  heights[full ^ (1 << r)]) for r in range(n))


def append_vertex(rows, outgoing):
    bit = 1 << len(rows)
    return tuple(row if outgoing & (1 << i) else row | bit for i, row in enumerate(rows)) + (outgoing,)


def height(state, address):
    h, e, u, g = state
    while address:
        if address & 1:
            h, e, u = h + u - e, g, 2 * u - g
        else:
            e, u = 0, 2 * u
        address //= 2
    return h


def ordered_covers(rows):
    counts = [0] * len(rows)
    for order in permutations(range(len(rows))):
        for cut in range(1 << (len(rows) - 1)):
            if all(cut & (1 << j) or rows[a] & (1 << b)
                   for j, (a, b) in enumerate(zip(order, order[1:]))):
                counts[cut.bit_count()] += 1
    return tuple(counts)


def neutral_flips(first, second):
    n = len(first)
    orbit = {tuple(sum(((second[p[i]] >> p[j]) & 1) << j for j in range(n))
                   for i in range(n)) for p in permutations(range(n))}
    for i, j in combinations(range(n), 2):
        rows = list(first)
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
        if tuple(rows) in orbit:
            yield (i, j), tuple(rows)


def classify(v, w, target, totals, flat):
    h, e, u, g = v
    k, f, t, z = w
    determinant = u * z - t * g
    for parity in range(2):
        for sign in (-1, 1):
            numerator = z * (target - sign - h + e * parity) - g * (target + sign - k + f * parity)
            if determinant:
                totals["nonsingular"] += 1
                x, remainder = divmod(numerator, determinant)
                if not remainder and x >= 0 and x % 2 == parity:
                    totals["addresses"] += 1
                    if (height(v, x), height(w, x)) == (target - sign, target + sign):
                        totals["hits"] += 1
            elif numerator:
                totals["inconsistent"] += 1
            else:
                assert (u, g) == (t, z)
                flat[((h + k + parity * (2 * u - e - f)) // 2,
                      parity * g, 2 * u - parity * g, g)] += 1


def main():
    tiles = schema(5)[0]
    a, b = (tuple(tournament(m, 5, tiles)) for m in (1, 5))
    assert ordered_covers(a) == ordered_covers(b) == (9, 66, 186, 240, 120)
    flips = dict(neutral_flips(a, b))
    assert set(flips) == {(0, 2), (2, 4)} and flips[2, 4] == b
    v, w = registers(a)[4], registers(b)[4]
    assert (v, w) == ((9, 1, 9, 1), (9, 1, 11, 1))
    for x in range(128):
        assert height(w, x) - height(v, x) == 2 * x
    for x in range(16):
        grown = []
        for rows in (a, b):
            for i in range(x.bit_length()):
                rows = append_vertex(rows, (1 << 4) if x & (1 << i) else 0)
            grown.append(registers(rows)[4][0])
        assert grown == [height(v, x), height(w, x)]
    assert [registers(append_vertex(rows, 13))[-1] for rows in (a, b)] == [
        (25, 2, 50, 9), (23, 2, 50, 9)]
    assert (height(v, 1), height(w, 1)) == (17, 19)
    print("ordered covers", ordered_covers(a), "physical flips", sorted(flips))
    print("six-site pair", (23, 25), "common root (e,u,g)", (2, 50, 9))
    target = 2**60 * (2**61 - 1)
    counts, flat = [Counter() for _ in range(3)], [Counter() for _ in range(3)]

    def visit(first, second, depth):
        for v, w in zip(registers(first), registers(second)):
            classify(v, w, target, counts[depth], flat[depth])
        if depth < 2:
            for mask in range(1 << len(first)):
                visit(append_vertex(first, mask), append_vertex(second, mask), depth + 1)

    for second in flips.values():
        visit(a, second, 0)
    for depth, (total, seeds) in enumerate(zip(counts, flat)):
        assert total["hits"] == 0
        print("extra vertices", depth, dict(total), "compatible", sum(seeds.values()))
        print("flat states (midpoint, ending, split, deletion)", sorted(seeds.items()))
    assert set(flat[1]) == {(16, 0, 36, 9), (24, 0, 100, 9), (72, 9, 91, 9)}
    assert len(flat[2]) == 18


if __name__ == "__main__":
    main()
