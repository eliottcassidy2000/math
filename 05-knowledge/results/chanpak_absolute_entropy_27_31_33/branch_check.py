"""Check relative triangle contacts of the Petersen and Hoffman–Singleton graphs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import ceil
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "nested_moore_shells_edge_grid_20261126"))
from nested_shells import hs, petersen


def contact_profile(rows, i, j, k):
    all_bits = (1 << len(rows)) - 1
    exterior = all_bits ^ ((1 << i) | (1 << j) | (1 << k))
    a = rows[i] ^ rows[j]
    b = rows[i] ^ rows[k]
    return tuple(sorted((u & v & exterior).bit_count()
                        for u in (a, ~a) for v in (b, ~b)))


def switch(rows, marking):
    all_bits = (1 << len(rows)) - 1
    return [(row ^ marking ^ (all_bits if marking >> i & 1 else 0)) & ~(1 << i)
            for i, row in enumerate(rows)]


def minority(rows, i, j):
    mask = ((1 << len(rows))-1) ^ ((1 << i) | (1 << j))
    d = ((rows[i] ^ rows[j]) & mask).bit_count()
    return min(d, len(rows)-2-d)


def cyclic(rows, i, j, k):
    return (rows[i] >> j & 1) == (rows[j] >> k & 1) == (rows[k] >> i & 1)


def check_graph(graph, degree):
    n = len(graph)
    rows = [sum(1 << v for v in neighbors) for neighbors in graph]
    scrambled = switch(rows, sum(1 << i for i in range(0, n, 3)))
    d = degree
    empty = tuple(sorted((n-3*d, d-1, d-1, d-1)))
    occupied = tuple(sorted((n-3*d+1, d-2, d-1, d-1)))
    occurrences = Counter()
    flagged = Counter()
    triplets = list(combinations(range(n), 3))
    for i, j, k in triplets:
        observed = contact_profile(scrambled, i, j, k)
        independent = j not in graph[i] and k not in graph[i] and k not in graph[j]
        assert observed == (empty if independent else occupied)
        assert observed == contact_profile(rows, i, j, k)
        occurrences[observed] += 1
        if observed == empty:
            flagged.update(((i,j), (i,k), (j,k)))
    pairs = list(combinations(range(n), 2))
    assert all(minority(scrambled, i, j) == 2*d-2 for i, j in pairs)
    if d >= 7:
        for i, j in pairs:
            assert flagged[i,j] == (0 if j in graph[i] else d*(d-2))
    else:
        assert empty == occupied  # Even a perfect profile read loses the distinction.

    # One observer is transitive; transposing its first two order positions
    # keeps all its labelled cyclic triples. The other observer stays fixed.
    order = [((1 << n)-1) ^ ((1 << (i+1))-1) for i in range(n)]
    other = [a ^ b for a, b in zip(order, scrambled)]
    changed = list(order)
    changed[0] ^= 1 << 1
    changed[1] ^= 1
    assert not any(cyclic(order, *t) or cyclic(changed, *t) for t in triplets)
    bad = [a ^ b for a, b in zip(changed, other)]
    failures = sum(minority(bad, i, j) != 2*d-2 for i, j in pairs)
    assert failures == 2*(n-2)
    print("degree", d, "profiles", dict(occurrences), "failed pairs after switch", failures)


if __name__ == "__main__":
    check_graph(petersen(), 3)
    check_graph(hs(), 7)
    c = Fraction(115, 3250)
    lower = (4*(1-c)*Fraction(50,3250) + c*c) * 1625**2 / 225
    assert lower == Fraction(25609, 36) and ceil(lower)-1 == 711
    print("balanced degree-57 cut rank at least", ceil(lower)-1)
