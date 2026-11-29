"""Six-point induced decks of every difference rule on the 25 elliptic points."""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path

import numpy as np

ORDER = 25
SIZE = 6
PAIRS = list(combinations(range(SIZE), 2))
REPO = Path(__file__).resolve().parents[3]


def classify():
    """Classify all 2^15 labeled orientations using the repository's 56 representatives."""
    classes = np.full(1 << len(PAIRS), -1, dtype=np.int16)
    heights = []
    for i, line in enumerate((REPO / 'session212/cycle-levels/classes6.rows').read_text().splitlines()):
        rows = list(map(int, line.split()))
        height = 0
        for perm in permutations(range(SIZE)):
            code = sum(((rows[perm[x]] >> perm[y]) & 1) << k for k, (x, y) in enumerate(PAIRS))
            assert classes[code] in (-1, i)
            classes[code] = i
            height += all((rows[x] >> y) & 1 for x, y in zip(perm, perm[1:]))
        heights.append(height)
    assert min(classes) == 0 and len(heights) == 56
    return classes, heights


def subsets():
    """Exactly one cyclic translation representative, by the necklace of positive gaps."""
    for rest in combinations(range(1, ORDER), SIZE - 1):
        pts = (0,) + rest
        gaps = tuple(b - a for a, b in zip(pts, pts[1:] + (ORDER,)))
        if gaps == min(gaps[i:] + gaps[:i] for i in range(SIZE)):
            yield pts


def signatures():
    marked = list(subsets())
    base = np.zeros(len(marked), dtype=np.int16)
    # Three four-bit tables map choosing directions to all fifteen induced edges.
    blocks = np.zeros((3, 16, len(marked)), dtype=np.int16)
    for j, points in enumerate(marked):
        channels = [0] * 12
        for k, (x, y) in enumerate(PAIRS):
            delta = points[y] - points[x]
            if delta > 12:
                base[j] |= 1 << k
                delta = ORDER - delta
            channels[delta - 1] |= 1 << k
        for k in range(12):
            group, bit = divmod(k, 4)
            for m in range(16):
                if (m >> bit) & 1:
                    blocks[group, m, j] |= channels[k]
    assert len(marked) == 7084
    return base, blocks


def transport(rule, multiplier):
    new = 0
    for d in range(1, 13):
        e = d if (rule >> (d - 1)) & 1 else -d
        target = (e * multiplier) % ORDER
        if target <= 12:
            new |= 1 << (target - 1)
    return new


def main():
    classes, height = classify()
    base, table = signatures()
    fixed = [r for r in range(4096) if transport(r, 6) == r]
    assert len(fixed) == 16
    total = Counter()
    rank = Counter()
    best = {}
    universal = {}
    all_heights = Counter()
    heightsets = {}
    for rule in range(4096):
        code = base ^ table[0, rule & 15] ^ table[1, (rule >> 4) & 15] ^ table[2, rule >> 8]
        counts = np.bincount(classes[code], minlength=56)
        support = int(np.count_nonzero(counts))
        distance = min((rule ^ r).bit_count() for r in fixed)
        total[distance, support] += 1
        best.setdefault((distance, support), rule)
        present = tuple(i for i, n in enumerate(counts) if n)
        readings = frozenset(height[i] for i in present)
        heightsets.setdefault(distance, set()).add(readings)
        if readings == frozenset(height):
            all_heights[distance] += 1
        if rule == fixed[0]:
            print('invariant representative', rule, 'full six-point count', 25 * int(sum(counts)))
            print('class IDs, H, multiplicities', [(i, height[i], 25 * int(counts[i])) for i in present])
        if support == 56:
            universal[rule] = min(int(n) for n in counts) * ORDER
        if rule in (4095, fixed[0]):
            print('rule',rule,'classes',support,'heights',sorted(readings))
        rank[distance] += 1
    print('distance,count,support histogram')
    for d, n in sorted(rank.items()):
        sub = sorted((s, c) for (e, s), c in total.items() if e == d)
        print(d, n, sub, 'all-height-rules',
              all_heights[d], 'distinct height sets',len(heightsets[d]))
    print('universal total',len(universal),'best minimum multiplicity',
          max(universal.values(), default=0))
    for (d, s), r in best.items():
        if s == 56:
            print('first universal at distance', d, 'mask',r,
                  'nearest invariant', min(fixed,key=lambda f:((f^r).bit_count(),f)))
    print('fixed',fixed)


if __name__ == '__main__':
    main()
