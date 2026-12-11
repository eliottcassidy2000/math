"""Exact finite-column squared norm and mass of the infinite Collatz edit operator."""

from collections import Counter, defaultdict
from itertools import combinations
import argparse


def prefix(code, steps):
    word = 0
    value = code
    for i in range(steps):
        if value & 1:
            word |= 1 << i
            value = (3 * value + 1) // 2
        else:
            value //= 2
    return word, value


def census(r):
    groups = defaultdict(list)
    n = 1 << r
    for a in range(n):
        w, t = prefix(a, r)
        weight = w.bit_count()
        denominator = 3**weight
        assert 0 <= t < denominator
        if r >= 2:
            assert (4*t // denominator) == (a >> (r-2))
        groups[weight, t].append((a, w))
    pairs = Counter()
    for group in groups.values():
        for (a, w), (b, v) in combinations(group, 2):
            d, s = a ^ b, w ^ v
            assert s.bit_length() >= d.bit_length() + 2
            pairs[(d << r) | s] += 2
    mass_numerator = sum(pairs.values())
    square_numerator = sum(c*c for c in pairs.values())
    assert (mass_numerator+n) * 3**r <= n * 4**r
    return len(pairs), mass_numerator, square_numerator


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('depths', nargs='*', type=int, default=[4, 8, 12, 16, 17])
    for r in parser.parse_args().depths:
        if r < 1:
            parser.error('depth must be positive')
        cells, mass, square = census(r)
        print(f'r={r} cells={cells} mass={mass}/{2**r} '
              f'squared_norm={square}/{4**r} ({square / 4**r:.12f})', flush=True)
