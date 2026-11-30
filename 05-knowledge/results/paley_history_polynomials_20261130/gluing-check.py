"""Check the reflection distances on both codes and all 2,047 neighbour syndromes."""
from collections import defaultdict
from itertools import combinations
from seam import paley


def binary_basis(rows):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length() - 1
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    return list(pivots.values())


def reflected_binary(row, mask):
    for j in range(1, 12):
        if mask >> (j - 1) & 1 and ((row >> j) ^ (row >> (23 - j))) & 1:
            row ^= (1 << j) | (1 << (23 - j))
    return row


def ternary_rank(rows):
    pivots = {}
    for original in rows:
        r = list(original)
        for i in range(len(r)):
            if not r[i]:
                continue
            if i not in pivots:
                pivots[i] = [(x * r[i]) % 3 for x in r]
                break
            c = r[i]
            r = [(x - c * y) % 3 for x, y in zip(r, pivots[i])]
    return len(pivots)


def masks_of_size(size):
    for subset in combinations(range(24), size):
        yield sum(1 << j for j in subset)


def main():
    first = binary_basis([row | (1 << 23) for row in paley(23)])
    last = [reflected_binary(row, 2047) for row in first]
    for mask in range(2048):
        corner = [reflected_binary(row, mask) for row in first]
        assert len(binary_basis(first + corner)) == 12 + mask.bit_count()
        assert len(binary_basis(last + corner)) == 23 - mask.bit_count()

    def syndrome(mask):
        return sum(((mask & row).bit_count() % 2) << i for i, row in enumerate(first))

    duads = {syndrome(mask) for mask in masks_of_size(2)}
    tetrads = defaultdict(list)
    for mask in masks_of_size(4):
        tetrads[syndrome(mask)].append(mask)
    assert len(duads) == 276 and 0 not in duads
    assert len(tetrads) == 1771 and 0 not in tetrads and not duads.intersection(tetrads)
    for family in tetrads.values():
        assert len(family) == 6 and sum(family) == (1 << 24) - 1
        assert all(not (a & b) for a, b in combinations(family, 2))

    rows = [[(r >> j) & 1 for j in range(11)] + [1] for r in paley(11)]
    assert ternary_rank(rows) == 6

    def ternary_corner(mask):
        inds = list(range(12))
        for j in range(1, 6):
            if mask >> (j - 1) & 1:
                inds[j], inds[11 - j] = inds[11 - j], inds[j]
        return [[r[j] for j in inds] for r in rows]

    last = ternary_corner(31)
    for mask in range(32):
        corner = ternary_corner(mask)
        assert ternary_rank(rows + corner) == 6 + mask.bit_count()
        assert ternary_rank(last + corner) == 11 - mask.bit_count()
    print('Reflected corners: 2048 binary and 32 ternary')
    print('Nonzero even syndromes:', len(duads), 'duads and', len(tetrads), 'sextets')


if __name__ == '__main__':
    main()
