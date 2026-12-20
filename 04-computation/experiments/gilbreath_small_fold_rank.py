"""Compression checks for actual small positive-depth absolute differences."""
from fractions import Fraction
from itertools import product
from math import isqrt


def check(ok, *args):
    if not ok:
        raise AssertionError(args)


def fold(row):
    return tuple(abs(x-y) for x, y in zip(row, row[1:]))


def readings(g):
    n = len(g)
    row = g
    forms = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    signs = []
    cells = []
    while len(row) > 1:
        nextforms = []
        for i, (a, b) in enumerate(zip(row, row[1:])):
            sign = 1 if b >= a else -1
            signs.append(sign)
            c = tuple(sign*(v-u) for u, v in zip(forms[i], forms[i+1]))
            check(sum(c) == 0 and abs(c[i+n-len(row)+1]) == 1)
            check(sum(u*v for u, v in zip(c, g)) == abs(a-b))
            nextforms.append(c)
            cells.append((abs(a-b), c, i+n-len(row)+1))
        row = fold(row)
        forms = nextforms
    return tuple(signs), cells


def pivots(cells, B):
    echelon = {}
    selected = []
    ends = set()
    for index, (value, c, end) in enumerate(cells):
        if value > B:
            continue
        ends.add(end)
        a = list(c[1:])
        for j in sorted(echelon):
            if a[j]:
                a = [x-a[j]*y for x, y in zip(a, echelon[j])]
        if any(a):
            j = next(i for i, t in enumerate(a) if t)
            echelon[j] = [Fraction(t, a[j]) for t in a]
            selected.append((index, value))
    check(len(ends) <= len(selected))
    return set(echelon), tuple(selected)


def compression():
    tests = rank_sum = 0
    for r in range(2, 7):
        for B in range(3):
            codes = set()
            for g in product(range(1, 5), repeat=r):
                signs, cells = readings(g)
                chosen, selected = pivots(cells, B)
                free = tuple(x-g[0] for i, x in enumerate(g[1:]) if i not in chosen)
                code = (signs, selected, free, g[0])
                check(code not in codes, code)
                codes.add(code)
                shifted_signs, shifted = readings(tuple(x+7 for x in g))
                check((signs, cells) == (shifted_signs, shifted))
                tests += 1
                rank_sum += len(selected)
    print('compression tests, total rank', tests, rank_sum)


def controls():
    X = 10**6
    s = bytearray([1])*(X+1)
    for p in range(2, isqrt(X)+1):
        if s[p]:
            s[p*p::p] = bytes((X-p*p)//p+1)
    primes = [i for i in range(3, X, 2) if s[i]]
    gaps = [(b-a)//2 for a, b in zip(primes, primes[1:])]
    count = repeats = 0
    longest = 0
    for i in range(len(gaps)-1):
        for j in range(i, len(gaps)):
            if gaps[j] % 4 != 2:
                break
            if j == i:
                continue
            g = tuple(gaps[i:j+1])
            rows = [g]
            while len(rows[-1]) > 1:
                rows.append(fold(rows[-1]))
            if rows[-1] != (4,):
                continue
            pos = 0
            for row in reversed(rows[:-1]):
                pos += int(row[pos+1] > row[pos])
                if row[pos] != (6 if row is g else 4):
                    break
            else:
                count += 1
                longest = max(longest, len(g))
                levels = tuple((v-2)//12 for v in g)
                small = sum(a == b for a, b in zip(levels, levels[1:]))
                check(small <= sum(v <= 8 for v in rows[1]))
                repeats += small
    print('actual free-four cores, equal-level pairs, longest', count, repeats, longest)


if __name__ == '__main__':
    compression()
    controls()
