"""Literal two-mark cores for the fourth digit and their synchronized presentation."""
from pathlib import Path
import sys

PRIOR = Path(__file__).resolve().parents[1] / 'h25_children_f1_hecke_20261130'
sys.path.insert(0, str(PRIOR))
from children import gap_set, height, relaxed
from reuse import decode, entries


# (offset, multiplier, raw slope, two marked vertices, outgoing bit masks)
FOURTH = [
    (41, 1, 272, (1, 6), (118, 108, 24, 113, 34, 68, 20)),
    (41, 7, 1904, (2, 8), (478, 428, 56, 368, 482, 449, 390, 268, 4)),
    (43, 1, 1088, (0, 3), (246, 252, 56, 209, 96, 200, 132, 20)),
    (43, 7, 7616, (0, 3), (502, 332, 440, 369, 226, 450, 388, 266, 16)),
    (45, 7, 3808, (0, 4), (490, 348, 473, 496, 417, 454, 144, 258, 64)),
    (47, 1, 544, (0, 7), (222, 252, 248, 48, 224, 65, 136, 40)),
    (47, 7, 3808, (1, 2), (502, 476, 440, 305, 480, 450, 140, 264, 64)),
    (49, 1, 544, (0, 1), (94, 76, 56, 112, 98, 3, 36)),
    (51, 1, 1088, (0, 5), (222, 204, 248, 240, 162, 67, 144, 32)),
    (51, 7, 7616, (1, 5), (398, 508, 344, 496, 353, 197, 385, 20, 160)),
    (53, 1, 1088, (7, 8), (426, 444, 473, 496, 481, 452, 259, 64, 128)),
    (53, 7, 3808, (0, 8), (182, 332, 440, 497, 354, 450, 389, 274, 1)),
    (55, 1, 1088, (0, 4), (234, 156, 249, 176, 225, 194, 10, 64)),
]


def literal_row(record):
    a, m, n, i, j, slope, word = record
    return int(a), int(m), int(slope), (int(i), int(j)), decode(int(n), word)


def extended():
    seen = set()
    for record in entries('sixth_rows.txt'):
        a, m, slope, (i,j), rows = literal_row(record)
        n = len(rows)
        assert 0 <= i < j < n and (a,m) not in seen
        seen.add((a,m))
        assert sum(height(relaxed(rows, r)) for r in (i,j)) == slope
        assert all(height(gap_set(rows, (1<<i)|(1<<j), k)) == m*a + (slope << k)
                   for k in (1,2))
        ratio, remainder = divmod(slope, 34*m)
        assert not remainder and ratio == 1 << (ratio.bit_length()-1)
        assert n + 10-ratio.bit_length() <= 14 and ratio <= 512
    assert seen == {(a,m) for a in range(89, 152, 2) for m in (1,7)}
    print('64 additional two-mark cores, covering every offset through 151, verified.')


def synchronize(rows, marks, sink_count, order):
    i, j = marks
    if rows[j] & (1 << i):
        i, j = j, i
    perm = (i, j) + tuple(u for u in range(len(rows)) if u not in marks)
    rows = tuple(sum(1 << v for v, old in enumerate(perm) if rows[u] & (1 << old))
                 for u in perm)
    for _ in range(sink_count):
        rows = tuple(row | (1 << len(rows)) for row in rows) + (0,)
    while len(rows) < order:
        rows += ((1 << len(rows)) - 1,)
    assert len(rows) == order and rows[0] & 2
    return rows


def check():
    shared = {(row[0], row[1]): row for row in
              map(literal_row, entries('two_mark_rows.txt'))}
    fourth = FOURTH + [shared[key] for key in ((45,1), (49,7), (55,7))]
    assert {(a, m) for a, m, *_ in fourth} == {(a, m) for a in range(41, 56, 2)
                                                 for m in (1, 7)}
    for a, m, slope, marks, rows in fourth:
        mark_mask = sum(1 << i for i in marks)
        assert sum(height(relaxed(rows, i)) for i in marks) == slope
        for k in (1, 2, 3):
            assert height(gap_set(rows, mark_mask, k)) == m*a + (slope << k)
        ratio, remainder = divmod(slope, 34*m)
        assert not remainder and ratio == 1 << (ratio.bit_length()-1)
        if (a, m) == (41, 7):
            # Use a larger raw slope here to fit the order-optimal uniform family.
            _, _, tuned_slope, marks, rows = shared[a,m]
            assert tuned_slope == 7616
            ratio = tuned_slope // (34*m)
        core = synchronize(rows, marks, 6-ratio.bit_length(), 10)
        assert height(gap_set(core, 3, 1)) == m*(a+34*64)
    print('16 labelled two-mark witnesses and 16 synchronized 10-vertex cores verified.')


if __name__ == '__main__':
    check()
    extended()
