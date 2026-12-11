"""Exact finite-column certificates for the native directional slope bounds."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import combinations

from edit_mass import prefix


def certificates(width):
    n = 1 << width
    sections = defaultdict(list)
    for a in range(n):
        word, endpoint = prefix(a, width)
        sections[word.bit_count(), endpoint].append((a, word))

    counts = defaultdict(lambda: [0, 0])
    for group in sections.values():
        for (a, w), (b, v) in combinations(group, 2):
            cell = counts[a ^ b, w ^ v]
            cell[a & 1] += 1
            cell[b & 1] += 1

    total = 3 * n**2
    odd = n**2
    for (d, _), (even_starts, odd_starts) in counts.items():
        square = (even_starts + odd_starts)**2
        total += 3 * square
        if d & 1:
            assert even_starts == odd_starts
            odd += 2 * square
        else:
            odd += 4 * even_starts * odd_starts
    return Fraction(total, n**2), Fraction(odd, n**2)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('width', nargs='*', type=int, default=[8, 12, 17])
    for width in parser.parse_args().width:
        if width < 1:
            parser.error('width must be positive')
        total, odd = certificates(width)
        print(f'width {width}: total >= {total} ({float(total):.10f}), '
              f'odd >= {odd} ({float(odd):.10f})', flush=True)
