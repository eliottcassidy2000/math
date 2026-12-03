"""Finite certificates for Ferrers row retention, direct projection and Pell edits."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from math import comb


def tetra(i):
    return comb(i + 2, 3)


def octa(i):
    return (2 * i**3 + i) // 3


def centered(i):
    return (i**3 - i) // 6


def denominations(shape, limit):
    rows = []
    i = 0
    while shape(i) <= limit:
        rows.append(shape(i))
        i += 1
    return rows


def missing(shape, slots, limit):
    rows = denominations(shape, limit)
    mask = (1 << (limit + 1)) - 1
    covered = 1
    for _ in range(slots):
        next_layer = 0
        for row in rows:
            next_layer |= covered << row
        covered = next_layer & mask
    holes = mask ^ covered
    result = set()
    while holes:
        bit = holes & -holes
        result.add(bit.bit_length() - 1)
        holes ^= bit
    return result


def representations(n, slots, rows):
    if slots == 1:
        if n in rows:
            yield (n,)
        return
    for i, row in enumerate(rows):
        if slots * row > n:
            break
        if n - row > (slots - 1) * rows[-1]:
            continue
        for tail in representations(n - row, slots - 1, rows[i:]):
            yield (row,) + tail


def blocked_inputs(shape, slots, delta, holes):
    ceiling = slots * (max(holes) - delta) // (slots - 1)
    candidates = defaultdict(set)
    for row in denominations(shape, ceiling)[1:]:
        for hole in holes:
            n = row + hole - delta
            if n <= ceiling:
                candidates[n].add(row)
    return [(n, diag) for n, rows in sorted(candidates.items())
            for diag in representations(n, slots, sorted(rows))]


def reachable_through(limit, keep):
    """Keys are retained submultisets of padded rows, with a positive member."""
    rows = denominations(tetra, limit)
    layers = [[] for _ in range(limit + 1)]
    for diag in combinations_with_replacement(rows, 5):
        n = sum(diag)
        if n <= limit:
            layers[n].append(diag)
    def keys(diag):
        return {key for key in combinations(diag, keep) if key[-1] > 0}
    active = layers[1]
    for n in range(2, limit + 1):
        retained = {key for diag in active for key in keys(diag)}
        active = [diag for diag in layers[n] if not retained.isdisjoint(keys(diag))]
        if not active:
            return n - 1
    return limit


def projection(holes):
    blocked = sorted(n for n in holes if n - 1 in holes and n - 2 in holes)
    witnesses = {
        36: ((2, 2, 2, 2, 2, 2), (4, 1, 1)),
        74: ((4, 2, 2, 2, 2, 2), (10, 4, 1)),
        80: ((4, 2, 2, 2, 2, 2, 2), (10, 4, 1, 1)),
        207: ((4, 4, 4, 4, 3, 2, 2), (20, 20, 4, 1, 1)),
        876: ((9, 8, 3, 2, 2, 2, 2), (120, 84, 4, 4)),
    }
    assert blocked == list(witnesses)
    for n, (idx, repair) in witnesses.items():
        assert len(idx) <= 7 and sum(map(octa, idx)) == n
        assert len(repair) <= 5 and set(repair) <= set(denominations(tetra, n))
        assert sum(map(centered, idx)) == sum(repair)
    print('Direct projection exceptions and their repaired tetrahedral areas:',
          [(n, sum(repair)) for n, (_, repair) in witnesses.items()])


def diagonal():
    x, y = 1, 5
    for _ in range(64):
        assert y*y - 8*x*x == 17
        a = 5 + 2*x*x
        h = (-1-x, -1+x, (1-y)//2, (1+y)//2, -2)
        assert (sum(h), sum(i*i for i in h), sum(i**3 for i in h)) == (-3, 3*a, 3)
        idx = [a+i for i in h]
        assert min(idx) >= 2
        for shape in (centered, octa):
            assert sum(map(shape, idx)) == 5*shape(a) + 1
        x, y = 3*x+y, 8*x+3*y
    for r in range(1, 60, 2):
        a = (55+r*r)//2
        idx = [a+i for i in (7, -5, -6, r, -r)]
        assert sum(map(centered, idx)) == 5*centered(a)+1
        assert sum(map(octa, idx)) == 5*octa(a)
    print('Verified 64 simultaneous Pell lifts and 30 fixed-octahedral lifts.')


def main():
    e4 = missing(tetra, 4, 343867)
    e5 = missing(octa, 5, 11579)
    e6 = missing(octa, 6, 309)
    assert (len(e4), max(e4), len(e5), max(e5)) == (241, 343867, 180, 11579)
    assert sorted(e6) == [17, 35, 55, 61, 73, 79, 80, 200, 206, 213, 225, 309]
    assert e6 <= e5
    cases = [(tetra, 5, 1, e4, 11, 11), (tetra, 6, 0, e4, 4, 4),
             (octa, 7, 1, e6, 1, 1), (octa, 8, 0, e6, 1, 1),
             (octa, 6, 1, e5, 23, 18), (octa, 7, 0, e5, 46, 32)]
    for shape, slots, delta, holes, count, heights in cases:
        blocked = blocked_inputs(shape, slots, delta, holes)
        assert len(blocked) == count and len({n for n, _ in blocked}) == heights
        if shape is tetra and slots == 5:
            assert [n for n, _ in blocked] == [20, 36, 107, 271, 662, 1156, 1612, 2040, 2056, 2612, 2742]
        print(shape.__name__, slots, 'rows, delta', delta, 'blocked diagrams', count,
              'at', heights, 'heights', blocked if count <= 11 else '')
    for n, target in ((79, (1, 1, 1, 19, 19, 19, 19)), (80, (6, 6, 6, 6, 6, 6, 44))):
        assert list(representations(n, 7, denominations(octa, n))) == [target]
    assert reachable_through(12, 3) == 5
    assert reachable_through(2743, 2) == 2743
    print('Coherent five-slot path first fails at 6 with two edits and 2743 with three.')
    projection(e5)
    diagonal()


if __name__ == '__main__':
    main()
