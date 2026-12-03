"""Recover the flip subset on each of the two Fermat hosts from a marked score and one cut."""

from itertools import product
from math import comb
from pathlib import Path
import sys

HOSTS = Path(__file__).resolve().parent.parent / 'five_site_fermat_lifts_20261203'
sys.path.insert(0, str(HOSTS))
from lift_check import ARC_CHARTS, HALF, MARKS, entropy, flip, physical_host

CUTS = ((2, 3, 7, 8, 13, 19, 20), (6, 7, 10, 11, 12, 15, 67, 68, 77, 78))
WEIGHTS = ((55, -231, -351, 528), (-3160, -1431, 1891, 2701))


def check_host(index):
    start = physical_host(index)
    phases = {}
    mixed_readings = set()
    scores = set()
    synchronous = []
    for bits in product(range(2), repeat=4):
        a, b, c, d = bits
        board = start
        for active, arc in zip(bits, ARC_CHARTS[index]):
            if active:
                board = flip(board, *arc)
        indices = [1 + board[v].bit_count() for v in MARKS[index]]
        assert min(indices) >= 2
        score = sum(comb(j + 1, 3) for j in indices)
        change = score - HALF[index]
        assert change == sum(bit * weight for bit, weight in zip(bits, WEIGHTS[index]))
        measured = entropy(board, CUTS[index])
        predicted = (11 + a + 2*b, 16 - a + 2*b + 2*c)[index]
        assert measured == predicted
        phases[bits] = change % 5
        mixed_readings.add((change % 5, measured))
        scores.add(score)
        if change == a:
            synchronous.append(bits)
    assert len(mixed_readings) == len(scores) == 16
    assert synchronous == [(0, 0, 0, 0), (1, 1, 1, 1)]
    print(f'Order {len(start)}: sixteen mixed readings, sixteen integer scores, two synchronized corners')
    return phases


def main():
    low, high = (check_host(i) for i in (0, 1))
    colors = set()
    for b, c, d in product(range(2), repeat=3):
        first = (0, b, c, d)
        second = (1, b, c, d)
        pair = (low[first], high[first])
        assert pair == (low[second], high[second])
        assert pair == ((-b - c - 2*d) % 5, (-b + c + d) % 5)
        colors.add(pair)
    assert len(colors) == 8
    print('The joint mod-five colors separate all eight neutral settings and erase the core bit.')


if __name__ == '__main__':
    main()
