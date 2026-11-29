"""All 171 one-arc changes from each order of the three triangular factors."""
import sys
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path

from petersen_support import WITNESS, SHARP

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'chanpak_gap_star_ports_20261122'))
from replay import flipped, subpaths


def parity_masses(values):
    return sum(values), sum((-1)**s.bit_count() * x for s, x in enumerate(values))


def block_data(rows):
    full = (1 << len(rows)) - 1
    reverse = tuple(r ^ full ^ (1 << i) for i, r in enumerate(rows))
    h = subpaths(rows)
    h[0] = 1

    def tagged(r):
        return [parity_masses([x*h[full ^ s] for s, x in enumerate(subpaths(r, 1 << v))])
                for v in range(len(r))]
    changes = [subpaths(flipped(rows, i, j))[-1] - h[-1] for i, j in combinations(range(len(rows)), 2)]
    return h[-1], parity_masses([x*h[full ^ s] for s, x in enumerate(h)]), tagged(rows), tagged(reverse), changes


def census(blocks):
    counts = Counter()
    full_height = prod(b[0] for b in blocks)
    for h, _, _, _, changes in blocks:
        for change in changes:
            counts[change * (full_height // h)] += 1
    for i, j in combinations(range(len(blocks)), 2):
        exterior = prod(b[0] for b in blocks[:i] + blocks[j+1:])
        middle = blocks[i+1:j]
        unsigned = prod(b[1][0] for b in middle)
        signed = prod(b[1][1] for b in middle)
        for left, sign_left in blocks[i][2]:
            for right, sign_right in blocks[j][3]:
                counts[exterior*(left*unsigned*right - sign_left*signed*sign_right)] += 1
    return counts


if __name__ == '__main__':
    triangle = block_data((2, 4, 1))
    for rows, minimum in ((WITNESS, -432), (SHARP, 2052)):
        large = block_data(rows)
        for position in range(4):
            counts = census([triangle]*position + [large] + [triangle]*(3-position))
            assert sum(counts.values()) == 171 and min(counts, key=abs) == minimum
        print('Closest change in all four placements:', minimum)
