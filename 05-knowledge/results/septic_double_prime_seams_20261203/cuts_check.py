"""Exhaustive fixed and adaptive ordinary cut-entropy probes on the Fermat board."""
from functools import cache
from itertools import combinations

from tournaments_check import at_root, flip, hamilton, inflate, seven

BASE = inflate(at_root((190, 220, 248, 240, 96, 194, 129, 16), 2), seven(0))
EDITS = (((0, 1), (0, 6), (5, 13), (7, 12)),
         ((0, 1), (5, 11), (5, 12), (7, 12)),
         ((0, 8), (5, 12), (8, 12), (2, 3)))
FULL = (1 << len(BASE)) - 1


def edited(edges, shift=0):
    def rotate(v):
        return (v + shift) % 7 if v < 7 else v
    rows = BASE[:]
    for u, v in edges:
        flip(rows, rotate(u), rotate(v))
    return rows


def entropy(rows, cut):
    other = FULL ^ cut
    ranks = 0
    for polarity in (0, other):
        pivots = {}
        active = cut
        while active:
            bit = active & -active
            active ^= bit
            v = (rows[bit.bit_length() - 1] & other) ^ polarity
            while v:
                lead = v & -v
                if lead not in pivots:
                    pivots[lead] = v
                    ranks += 1
                    break
                v ^= pivots[lead]
    return ranks


@cache
def pair_mask(fiber):
    return sum(1 << (j*(j-1)//2 + i) for i, j in combinations(fiber, 2))


def partitions(states):
    """Identify partitions by exactly their set of indistinguishable state pairs."""
    catalogue = {}
    for cut in range(1, 1 << 13):
        groups = {}
        for index, rows in enumerate(states):
            groups.setdefault(entropy(rows, cut), []).append(index)
        fibers = tuple(tuple(indices) for indices in groups.values())
        collision = sum(map(pair_mask, fibers))
        catalogue[collision] = fibers
    return catalogue


def verify_universe(states, expect, want_adaptive):
    catalogue = partitions(states)
    collisions = tuple(catalogue)
    one = max(map(len, catalogue.values()))
    fixed = min((x & y).bit_count() for x, y in combinations(collisions, 2))
    assert (one, len(catalogue), fixed) == expect

    @cache
    def separable(fiber):
        return len(fiber) <= one and any(
            not (query & pair_mask(fiber)) for query in collisions)

    adaptive = any(all(map(separable, fibers)) for fibers in catalogue.values())
    assert adaptive == want_adaptive
    print(len(states), 'states; readings, partitions, minimum two-cut collisions:',
          *expect, 'adaptive pair:', adaptive)


def signatures(states, cuts):
    return [tuple(entropy(board, cut) for cut in cuts) for board in states]


def main():
    endpoints = [edited(arcs, shift) for arcs in EDITS for shift in range(7)]
    assert len({tuple(x) for x in endpoints}) == 21
    assert [hamilton(board) for board in endpoints[::7] + [BASE]] == [
        65539, 65539, 458761, 458759]
    assert [entropy(board, 3968) for board in endpoints + [BASE]] == (
        [5]*7 + [7]*7 + [8]*7 + [6])
    second = {9: 1516, 10: 1134, 11: 4710, 12: 1206}
    codes = []
    for board in endpoints:
        a = entropy(board, 5732)
        codes.append((a, entropy(board, second[a])))
    assert len(set(codes)) == 21
    print('Adaptive readings in translation order:', codes)
    assert len(set(signatures(endpoints + [BASE], (6939, 3190, 79)))) == 22
    verify_universe(endpoints, (6, 3568, 4), True)
    verify_universe(endpoints + [BASE], (6, 3795, 4), False)
    for arcs, cuts, expected_count in zip(
            EDITS, ((4275, 166), (3968, 3126), (1433, 179)), (243, 167, 270)):
        cube = [edited([edge for i, edge in enumerate(arcs) if mask >> i & 1])
                for mask in range(16)]
        assert len(set(signatures(cube, cuts))) == 16
        verify_universe(cube, (6, expected_count, 0), True)


if __name__ == '__main__':
    main()
