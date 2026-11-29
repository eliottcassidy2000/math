"""Exact one/two physical reversals from the invariant 25-vertex tournament."""
from collections import Counter
from itertools import combinations

import numpy as np

from quintic_deck import ORDER, SIZE, PAIRS, classify


def physical_codes(rule):
    points = np.array(list(combinations(range(ORDER), SIZE)), dtype=np.uint8)
    base = np.zeros(len(points), dtype=np.int16)
    locations = {edge: [] for edge in combinations(range(ORDER), 2)}
    for i, (a, b) in enumerate(PAIRS):
        left, right = points[:, a], points[:, b]
        for d in range(1, 13):
            forward = d if (rule >> (d - 1)) & 1 else ORDER - d
            base[right - left == forward] |= 1 << i
        for edge in locations:
            selected = np.flatnonzero((left == edge[0]) & (right == edge[1]))
            locations[edge].append((selected, 1 << i))
    return base, locations


def main():
    classes, heights = classify()
    base, locations = physical_codes(396)
    successful = Counter()
    for step, orbit_size in ((1, 125), (2, 125), (5, 25), (10, 25)):
        first = (0, step)
        single = base.copy()
        for indices, bit in locations[first]:
            single[indices] ^= bit
        first_classes = classes[single]
        counts = np.bincount(first_classes, minlength=56)
        missing = np.flatnonzero(counts == 0)
        print('single', step, 'deck', 56 - len(missing), 'heights',
              sorted({h for i,h in enumerate(heights) if counts[i]}))
        if step % 5:
            assert list(missing) == [27, 44]
        else:
            assert len(missing) == 33
        local = Counter()
        for other, entries in locations.items():
            if other == first:
                continue
            new = counts.copy()
            for indices, bit in entries:
                new -= np.bincount(first_classes[indices], minlength=56)
                new += np.bincount(classes[single[indices] ^ bit], minlength=56)
            if new.min() > 0:
                kind = ('shared' if set(first) & set(other) else 'disjoint',
                        'internal' if (other[0] - other[1]) % 5 == 0 else 'external')
                local[kind] += 1
                successful[kind] += orbit_size
            if first == (0,1) and other == (2,15):
                assert new.min() > 0
        print('successful partners', step, local)
    assert successful == {('disjoint','external'): 12000}
    print('unordered universal edit pairs', sum(successful.values()) // 2)


if __name__ == '__main__':
    main()
