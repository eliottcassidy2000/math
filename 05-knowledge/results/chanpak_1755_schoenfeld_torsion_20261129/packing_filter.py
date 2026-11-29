"""Filter candidate receivers by the positive expansion over disjoint odd cycles.

Read the output of unit_receivers.cpp from stdin. All arithmetic is integral.
"""
from collections import Counter
from itertools import combinations
from math import gcd
import sys

TARGET = (1 << 60) * ((1 << 61) - 1)


def determinant(a, b):
    return a[0] * b[1] - a[1] * b[0]


def reduce_pair(points, target):
    x, y = target
    if min(x, y) < 0:
        return 'positive lower bound'
    if x % 2 or y % 2:
        return 'parity'
    target = x // 2, y // 2
    signs = [determinant(v, target) for v in points]
    if min(signs) > 0 or max(signs) < 0:
        return 'positive slopes'
    index = gcd(*(determinant(a, b) for a, b in combinations(points, 2)))
    if index and any(k % index for k in signs):
        return 'integral lattice'
    return None


def main():
    surjections = [[0] * 7 for _ in range(121)]
    surjections[0][0] = 1
    for n in range(1, 121):
        for r in range(1, 7):
            surjections[n][r] = r * (surjections[n-1][r] + surjections[n-1][r-1])
    stats = Counter()
    count = 0
    for line in sys.stdin:
        label, *fields = line.split()
        if label == 'profile':
            values = list(map(int, fields))
            key = values[:4]
            a, b = values[4:10], values[10:16]
            vals = [tuple(sum(c * t for c, t in zip(row, s[1:])) for row in (a, b))
                    for s in surjections]
        elif label == 'survivor':
            *chart, n = map(int, fields)
            assert chart == key
            count += 1
            points = vals[1 + (n + 1) % 2:n:2]
            for sign in [1, -1]:
                rhs = (TARGET-sign-vals[n][0], TARGET+sign-vals[n][1])
                rejection = reduce_pair(points, rhs)
                if not rejection:
                    print('open', *key, n, sign)
                stats[rejection or 'open'] += 1
        elif label == 'units':
            print(line.rstrip())
    print('input chart/size cases:', count, 'outcomes by endpoint order:', dict(stats))


if __name__ == '__main__':
    main()
