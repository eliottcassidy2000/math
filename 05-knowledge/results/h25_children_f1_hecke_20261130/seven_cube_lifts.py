"""Check shared apex masks, fixed old repairs, and simultaneous affine lifts."""
from collections import defaultdict
from pathlib import Path
import sys


def source(d):
    mask = 278
    for axis, bundle in enumerate((1310740, 4099, 33536)):
        if d & (1 << axis):
            mask ^= bundle
    return mask


def compare_local_parameters(rows):
    for radius in (0, 1, 2):
        shared = [defaultdict(set) for _ in range(3)]
        for d, repair, apex, core, deletes in rows:
            if repair.bit_count() > radius:
                continue
            for coverage, label in zip(shared, (apex, repair, (apex, repair))):
                coverage[label].add(d)
        maxima = [max(map(len, coverage.values())) for coverage in shared]
        common = sorted(apex for apex, ds in shared[0].items() if len(ds) == 8)
        assert tuple(maxima) == [(1, 5, 1), (5, 7, 2), (8, 7, 2)][radius]
        assert common == ([2, 41, 48, 67, 101] if radius == 2 else [])
        print(f"radius {radius}: coverage (apex, repair, pair) {maxima}; common apex {common}")


def count_affine_lifts(rows, radius, require_deletion):
    # Keep 21 old edges in the low bits, followed by the seven apex bits.
    states = [set() for _ in range(8)]
    for d, repair, apex, core, deletes in rows:
        if repair.bit_count() <= radius and (deletes or not require_deletion):
            states[d].add((apex << 21) | (source(d) ^ repair))
    # For each first direction, keep the four lists of its potential even ends.
    pairs = []
    for i in (0, 2, 4, 6):
        even_end = defaultdict(list)
        for w in states[i]:
            for z in states[i + 1]:
                even_end[w ^ z].append(w)
        pairs.append(even_end)
    first_directions = set(pairs[0]).intersection(*pairs[1:])
    lifts = 0
    for direction in first_directions:
        ends0, ends2, ends4, ends6 = [pair[direction] for pair in pairs]
        last = set(ends6)
        # These four endpoints form a parallelogram precisely when their XOR vanishes.
        for w0 in ends0:
            for w2 in ends2:
                lifts += sum((w0 ^ w2 ^ w4) in last for w4 in ends4)
    return len(first_directions), lifts


if __name__ == "__main__":
    rows = [tuple(map(int, row.split())) for row in Path(sys.argv[1]).read_text().splitlines()]
    radius = max(repair.bit_count() for d, repair, apex, core, deletes in rows)
    assert len(rows) == {2: 1257, 3: 7865}[radius]
    compare_local_parameters(rows)
    for r in range(1, radius + 1):
        for deletion in (False, True):
            directions, n = count_affine_lifts(rows, r, deletion)
            assert n == 0
            assert directions == (0 if deletion else [0, 22, 14721][r-1])
            print(f"radius {r}, deletion required {deletion}: {directions} first directions, {n} affine lifts")
