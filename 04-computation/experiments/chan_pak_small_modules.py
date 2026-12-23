"""Permutation orbit certificate for the ordinary modules of order at most five."""
from collections import Counter
from itertools import combinations, permutations
from chan_pak_adaptive_gap import FOUR, profile, strong

REPS = {
    1: [(0,)],
    2: [],
    3: [(2, 4, 1)],
    4: [tuple(FOUR)],
    5: [(16, 1, 3, 7, 14), (16, 1, 19, 7, 10), (16, 17, 3, 7, 12),
        (16, 9, 3, 5, 14), (16, 9, 3, 21, 6), (24, 17, 3, 6, 12)]
}


def relabel(a, order):
    return tuple(sum(((a[i] >> j) & 1) << k for k, j in enumerate(order))
                 for i in order)


def labelled(n):
    edges = tuple(combinations(range(n), 2))
    for code in range(1 << len(edges)):
        rows = [0]*n
        for index, (i, j) in enumerate(edges):
            if code >> index & 1:
                i, j = j, i
            rows[i] |= 1 << j
        yield tuple(rows)


def main():
    observed = Counter()
    for n, reps in REPS.items():
        seen = set()
        for a in reps:
            orbit = {relabel(a, order) for order in permutations(range(n))}
            assert not orbit.intersection(seen)
            seen.update(orbit)
            observed[profile(a, 0)[:2]] += 1
        assert seen == {x for x in labelled(n) if strong(x)}
        print(n, len(seen), [profile(a, 0)[:2] for a in reps])
    assert observed == Counter([(1, 2), (3, 12), (5, 32), (9, 84), (9, 84),
                                (11, 100), (13, 104), (15, 108), (15, 120)])
    digits = {profile((16, 17, 3, 7, 12), m)[2] for m in range(32)}
    assert len(digits) == 32 and min(digits) == 0 and max(digits) < 100
    assert 11**100 < 100**53
    # Exact upper bounds for 2^(-59/100) and (5/32)^(59/100).
    assert 10000**100 < 6644**100 * 2**59
    assert 10000**100 * 5**59 < 3347**100 * 32**59
    assert 6644 + 3347 < 10000


if __name__ == "__main__":
    main()

