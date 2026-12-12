"""Enumerate unordered nondegenerate planes and check one-error cut transfer."""
import argparse
from collections import Counter
from itertools import combinations

from interlaced_planes import parity
from two_sided_section_collisions import cut_masses, next_sections


def short_matching(points):
    directions = [points[0] ^ point for point in points[1:]]
    short = min(directions)
    if short and short < max(direction & -direction for direction in directions):
        return directions.index(short)
    return None


def census(table):
    n = len(table)
    counts = Counter()
    for a, b, c in combinations(range(n), 3):
        d = a ^ b ^ c
        if d <= c:
            continue
        raw = short_matching((a, b, c, d))
        values = [table[a], table[b], table[c], table[d]]
        error = values[0] ^ values[1] ^ values[2] ^ values[3]
        if not error:
            counts['raw', 0] += 24 * (raw is not None)
            out = short_matching(values)
            counts['out', 0] += 24 * (out is not None)
            if raw is not None and out is not None:
                counts['same' if raw == out else 'different', 0] += 24
            continue
        if error & (error - 1):
            continue
        j = error.bit_length()
        counts['raw', j] += 24 * (raw is not None)
        repaired = []
        for i in range(4):
            values[i] ^= error
            repaired.append(short_matching(values))
            values[i] ^= error
        good = [pair for pair in repaired if pair is not None]
        assert len(good) in (0, 2) and len(set(good)) <= 1
        counts['out', j] += 6 * len(good)
        counts['different', j] += 6 * sum(pair != raw for pair in good
                                          if raw is not None)
    return counts


def check(width, denominator, offset):
    old = Counter()
    for h in range(1, width + 1):
        n = 1 << h
        previous_n = n // 2
        q = parity(h)
        inverse = pow(denominator, -1, n)
        row = census([q[(inverse*(x-offset)) % n] for x in range(n)])
        arrivals = 12 * previous_n * (previous_n-1)
        for side in ('raw', 'out'):
            assert row[side,h] == 4*old[side,0] - row[side,0] + arrivals
            for j in range(1, h):
                assert row[side,j] == 2*old[side,j]
        for j in range(1, h):
            assert row['different',j] == old['different',j]
        g, endpoints = [0], [0]
        same = swapped = 0
        for r in range(1, h):
            g, endpoints = next_sections(g, endpoints)
            _, match, switch = cut_masses(g, endpoints, denominator, offset, h-r)
            same += match
            swapped += switch
        assert 4**h * same == row['same',0]
        assert 4**h * swapped == row['different',0]
        old = row
    print(f'h={width} denominator={denominator}', 'zero raw/out',
          old['raw',0], old['out',0], 'one error raw/out/different',
          *(sum(old[side,j] for j in range(1,width+1))
            for side in ('raw','out','different')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('width', type=int, choices=range(1,10))
    args = parser.parse_args()
    for den, off in ((1,0),(9,2),(27,14)):
        check(args.width, den, off)
