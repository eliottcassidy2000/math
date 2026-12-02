"""The cutoff jump, all circular repairs of the 63 core, and the Mersenne seam."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "shadow_entropy_prescribed_switch_20261202"))
from circular_heights import downset

CORE = (238, 236, 248, 240, 195, 16, 160, 32)


def height(rows):
    @cache
    def end(sites, last):
        rest = sites ^ (1 << last)
        if not rest:
            return 1
        return sum(end(rest, i) for i, row in enumerate(rows)
                   if (rest >> i) & (row >> last) & 1)

    full = (1 << len(rows)) - 1
    return sum(end(full, last) for last in range(len(rows)))


def flip(rows, edge):
    i, j = edge
    result = list(rows)
    result[i] ^= 1 << j
    result[j] ^= 1 << i
    return tuple(result)


def subset(rows, sites):
    return tuple(sum(((rows[i] >> j) & 1) << t for t, j in enumerate(sites)) for i in sites)


def add(rows, mask):
    n = len(rows)
    return tuple(row | ((1 - ((mask >> i) & 1)) << n) for i, row in enumerate(rows)) + (mask,)


def circular(rows):
    # A local in- or out-neighborhood fails transitivity iff it contains a triangle.
    for i, j, k in combinations(range(len(rows)), 3):
        if (rows[i] >> j) & 1 == (rows[j] >> k) & 1 == (rows[k] >> i) & 1:
            triangle = (1 << i) | (1 << j) | (1 << k)
            for x, row in enumerate(rows):
                if not (triangle >> x) & 1 and (row & triangle) in (0, triangle):
                    return False
    return True


def word_height(bits):
    return 1 + 2 * sum(1 << max(0, j - i - 2)
                       for i in range(len(bits)) if bits[i]
                       for j in range(i + 1, len(bits)) if not bits[j])


def check_cutoff():
    frequencies = Counter()
    last_pair = []
    for _, _, entries in downset(468719):
        frequencies.update(entries.values())
        last_pair.extend(w for w, h in entries.items() if h == 468719)
    snapshots = [sum(v for h, v in frequencies.items() if h <= limit)
                 for limit in (458759, 467177, 468718, 468719)]
    assert snapshots == [526, 535, 535, 537]
    assert len(last_pair) == 2
    print("cutoff counts", snapshots, "last pair", sorted(last_pair))


def check_core():
    spectrum = Counter(height(subset(CORE, sites)) for k in range(1, 9)
                       for sites in combinations(range(8), k))
    assert dict(sorted(spectrum.items())) == {
        1: 159, 3: 26, 5: 29, 9: 14, 11: 6, 15: 8, 17: 1,
        19: 4, 23: 1, 25: 2, 33: 2, 37: 2, 63: 1}
    edges = list(combinations(range(8), 2))
    intermediate = {e: height(flip(CORE, e)) for e in edges}
    assert 31 not in intermediate.values()
    repair, thirty_one = {}, {}
    for e, f in combinations(edges, 2):
        board = flip(flip(CORE, e), f)
        if circular(board):
            repair[e, f] = (height(board), intermediate[e], intermediate[f])
        if height(board) == 31:
            thirty_one[e, f] = (intermediate[e], intermediate[f])
    assert repair == {((2, 4), (3, 4)): (65, 69, 61), ((4, 6), (4, 7)): (95, 73, 87)}
    assert thirty_one == {((0, 4), (3, 6)): (25, 73), ((1, 2), (5, 7)): (53, 37)}
    deletions = [subset(CORE, [i for i in range(8) if i != j]) for j in range(8)]
    assert [i for i, board in enumerate(deletions) if circular(board)] == [4]
    assert height(deletions[4]) == 1
    first = [q for q in range(256) if height(add(CORE, q)) == 127]
    assert first == [232]
    upward_edges = [e for e in edges if intermediate[e] == 127]
    assert upward_edges == [(1, 6), (2, 5)]
    restart = [flip(CORE, e) for e in upward_edges] + [add(CORE, 232)]
    for board in restart:
        assert not any(height(add(board, q)) == 255 for q in range(1 << len(board)))
        assert not any(height(flip(board, e)) == 255 for e in combinations(range(len(board)), 2))
    print("induced heights", sorted(spectrum), "circular repairs", repair,
          "height-31 contacts", thirty_one, "birth to 127", first)



def extension_heights(rows):
    n = len(rows)
    full = (1 << n) - 1
    incoming = tuple(full ^ row ^ (1 << i) for i, row in enumerate(rows))

    def endpoints(predecessors):
        dp = [[0] * n for _ in range(full + 1)]
        for sites in range(1, full + 1):
            for i in range(n):
                if sites & (1 << i):
                    rest = sites ^ (1 << i)
                    dp[sites][i] = sum(dp[rest][j] for j in range(n)
                                       if (rest & predecessors[i]) >> j & 1) if rest else 1
        return dp

    ends, starts = endpoints(incoming), endpoints(rows)
    pair = [[0] * n for _ in range(n)]
    for sites in range(1, full):
        for i, left in enumerate(ends[sites]):
            if left:
                for j, right in enumerate(starts[full ^ sites]):
                    pair[i][j] += left * right
    for q in range(full + 1):
        outside = [i for i in range(n) if not (q >> i) & 1]
        inside = [i for i in range(n) if (q >> i) & 1]
        yield (q, sum(ends[full][i] for i in outside) + sum(starts[full][j] for j in inside)
               + sum(pair[i][j] for i in outside for j in inside))


def strong(rows):
    full = (1 << len(rows)) - 1
    for reverse in (False, True):
        reached = 1
        previous = 0
        while reached != previous:
            previous = reached
            for i, row in enumerate(rows):
                if (previous >> i) & 1:
                    reached |= (full ^ row ^ (1 << i)) if reverse else row
        if reached != full:
            return False
    return True


def check_nested():
    for board, goal, expected in [(CORE, 127, [232]), (add(CORE, 232), 255, [])]:
        values = list(extension_heights(board))
        assert all(h == height(add(board, q)) for q, h in values)
        assert [q for q, h in values if h == goal and strong(add(board, q))] == expected
        cheap = [q for q, h in values if h <= goal]
        assert len(cheap) == 11
        for q in cheap:
            middle = add(board, q)
            assert not any(h == goal and strong(add(middle, r))
                           for r, h in extension_heights(middle))
    assert height(add(CORE, 245)) == 255
    print("strong extensions with one or two births: 63 to 127 has one then zero;",
          "that 127 to 255 has zero then zero; direct 63 to 255 has mask 245")

def check_seam():
    for n in range(2, 8):
        transitive = tuple(sum(1 << j for j in range(i + 1, n)) for i in range(n))
        for bits in product((0, 1), repeat=n):
            q = sum(bit << i for i, bit in enumerate(bits))
            assert word_height(bits) == height(add(transitive, q))
    for n in range(5, 35):
        hits = []
        for x, y in combinations(range(2, n - 1), 2):
            bits = [int(i in (0, x, y)) for i in range(n)]
            joint = word_height(bits)
            d = y - x
            predicted = ((1 << (n - 1)) + 1 +
                         ((1 << (n - 1 - y)) - (1 << (x - 1))) * (1 + (1 << d))
                         - (1 << max(1, d - 1)))
            assert joint == predicted
            if joint == (1 << (n - 1)) - 1:
                hits.append((x, y))
        assert hits == [((n - 1) // 2, n - (n - 1) // 2)]
    print("weighted inversions agree on every bit word of chain lengths 2–7;",
          "all interior pairs checked at lengths 5–34")


if __name__ == "__main__":
    check_cutoff()
    check_core()
    check_nested()
    check_seam()
