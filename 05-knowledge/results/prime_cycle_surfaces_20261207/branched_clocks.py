"""Exact character, degree and signature checks for the branched 19-actions."""
from collections import Counter
from itertools import product
from math import gcd

from suspension_signature import RANKS, direct_small, signature


def multiplicities(phase):
    labels = Counter()
    for k in product(*(range(1, r) for r in RANKS)):
        if sum(j * (36 // r) for j, r in zip(k, RANKS)) % 36 == phase:
            labels[k[3]] += 1
    return labels


def main():
    orders = (1, 2, 3, 6, 9, 18)
    for phase, ranks, multiplicity in [
        (0, (162, 76, 42, 16, 8, 0), (0, 8, 8, 9, 10, 10)),
        (18, (162, 78, 42, 18, 8, 0), (0, 8, 9, 8, 10, 10)),
    ]:
        labels = multiplicities(phase)
        assert tuple(sum(n for k, n in labels.items() if k % m == 0)
                     for m in orders) == ranks
        for k in range(18):
            assert labels[k] == multiplicity[orders.index(18 // gcd(k, 18))]
        assert [sum(n for k, n in labels.items() if k % 3 == j)
                for j in range(3)] == [42, 60, 60]
        print('Phase', phase, 'invariant ranks', ranks)
    weights = {pow(5, i, 19) for i in range(9)}
    assert weights.isdisjoint({-r % 19 for r in weights}) and len(weights) == 9
    assert len({pow(14, i, 19) for i in range(18)}) == 18
    assert 3 * (-5) % 19 == 4
    assert signature(5, 37)[0] == direct_small(5, 37) == -156384
    print('Affine action order 342, nine normal weights, fixed signature -156384')


if __name__ == '__main__':
    main()
