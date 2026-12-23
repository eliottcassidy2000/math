"""Exact tests for ternary multiplication and mixed Hamilton-cycle costs."""
from collections import Counter
from itertools import permutations
from math import isqrt
from chan_pak_23_squares import FULL, HUB, contacts, ends, square
from chan_pak_consecutive_tripling import paths


TILES = [
    ([50, 29, 10, 22, 11, 1], (1, 5), (5, 2), (5, 1, 0, 4, 3, 2)),
    ([18, 29, 10, 22, 11], (1, 0), (0, 2), (1, 0, 4, 3, 2)),
    ([50, 5, 42, 52, 41, 29], (3, 2), (0, 1), (3, 2, 5, 4, 0, 1)),
]


def check_tiles():
    for d, (rows, ins, outs, order) in enumerate(TILES):
        assert sorted(order) == list(range(len(rows)))
        older = 0
        for i in order:
            assert (older & rows[i]).bit_count() + (i in ins) <= 2
            older |= 1 << i
            for j in range(len(rows)):
                assert (rows[i] >> j & 1) == (rows[j] >> i & 1)
        counts = Counter()
        for p in permutations(order):
            if all(rows[i] >> j & 1 for i, j in zip(p, p[1:])):
                counts[p[0], p[-1]] += 1
        assert [[counts[a, b] for b in outs] for a in ins] == [[1, d], [0, 3]]


def compile_labels(digits):
    labels = {'start': 1}

    def insert(k, older):
        t = 4*(1+isqrt(max(labels.values())))
        while True:
            scale = 1
            if len(older) == 2:
                x, y = (labels[v] for v in older)
                scale = 4*t*t
                z = t**4-2*(x+y)*t*t+(x-y)**2
            elif len(older) == 1:
                z = t*t-labels[older[0]]
            else:
                z = t*t
            if z > scale*max(labels.values()) and {
                    i for i, v in labels.items() if square(z+scale*v)} == set(older):
                break
            t += 1
        for i in labels:
            labels[i] *= scale
        labels[k] = z

    prev = ['start']
    for step, digit in enumerate(digits):
        rows, ins, outs, order = TILES[int(digit)]
        edges = dict(zip(ins, prev))
        for i in order:
            earlier = [(step, j) for j in order if (step, j) in labels and rows[i] >> j & 1]
            insert((step, i), earlier+([edges[i]] if i in edges else []))
        prev = [(step, i) for i in outs]
    insert('end', [prev[1]])
    return labels


def check_square_sum():
    for word in ('1', '2', '10', '11', '12', '21'):
        values = compile_labels(word)
        assert ends(list(values.values()), values['start']) == Counter({values['end']: int(word, 3)})
    for j, want in {21: (7, 14), 23: (2, 3), 8: (0, 33), 9: (0, 2), 18: (46, 39)}.items():
        for n, val in zip((31, 32), want):
            data = ends(list(range(1, n+1)), j)
            assert sum(data.values()) == val
            if n == 31 and j in (21, 23):
                assert not data[4] and not data[17]
            if n == 31 and j == 21:
                assert data == Counter([2, 2, 11, 18, 26, 29, 31])
    assert [i for i in range(1, 32) if square(32+i)] == [4, 17]
    for r in (16, 1804):
        found = contacts(FULL, [r*r*i for i in range(1, 33)])
        assert (found == {(HUB, 21*r*r)}) == (r == 1804)
        assert isqrt(HUB+21*r*r)**2 == HUB+21*r*r


def check_tournaments():
    census = Counter()
    for mask in range(1, 511):
        rows = [2, 4, 1, 16, 32, 8]
        for i in range(3):
            for j in range(3):
                a, b = i, 3+j
                if not (mask >> (3*i+j) & 1):
                    a, b = b, a
                rows[a] |= 1 << b
        h = paths(tuple(rows))
        census[h] += 1
        if mask.bit_count() in (1, 8):
            assert h == 17
    assert min(census) == 17
    print("Mixed cuts", sorted(census.items()))


if __name__ == "__main__":
    check_tiles()
    check_tournaments()
    check_square_sum()
    print("Ternary blocks, square labels, sevenfold and Pell finishes passed")
