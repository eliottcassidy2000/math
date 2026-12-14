"""Strict chains in the carry-free triangle. No prime or random model needed."""
from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb


def longest(k):
    """Sort by x increasing, then y decreasing. Keep minimum tails by length."""
    tails = []
    for x in range(1 << k):
        mask = (1 << k) - 1 - x
        y = mask
        while True:
            i = bisect_left(tails, y)
            if i == len(tails):
                tails.append(y)
            else:
                tails[i] = y
            if not y:
                break
            y = (y-1) & mask
    return len(tails)


def full_grid(k):
    n = 1 << k
    a = [0] * (n+1)
    for y in range(n):
        prev = 0
        for x in range(n):
            a[x+1], prev = max(a[x], a[x+1], prev + int(not (x & y))), a[x+1]
    return a[-1]


def projection_order(shape, k):
    return sorted(range(3), key=lambda i: (comb(k, shape[i]), i))


def encode(points, k):
    groups = defaultdict(list)
    for p in points:
        shape = tuple(v.bit_count() for v in p)
        assert sum(shape) == k
        groups[shape].append(p)
    result = []
    for shape, items in sorted(groups.items()):
        a, b, _ = projection_order(shape, k)
        cols = tuple(tuple(sorted({p[i] for p in items})) for i in (a, b))
        assert all(len(col) == len(items) for col in cols)
        result.append((shape, cols))
    return tuple(result)


def decode(code, k):
    switches = []
    for shape, cols in code:
        a, b, c = projection_order(shape, k)
        left, right = [sorted(col, reverse=i == 2) for col, i in zip(cols, (a, b))]
        for u, v in zip(left, right):
            p = [0]*3
            p[a], p[b], p[c] = u, v, (1 << k) - 1 - u - v
            switches.append(tuple(p))
    return sorted(switches, key=lambda p: -p[2])


def test_paths():
    count = 0
    for length in range(1, 11):
        k = length.bit_length()
        for path in product((0, 1), repeat=length):
            for off in range(-sum(path), length-sum(path)+1):
                x, y = off, -off
                marks = []
                for t, step in enumerate(path, 1):
                    x += step
                    y += 1-step
                    if min(x, y) >= 0 and not (x & y):
                        marks.append(((x, y, (1 << k)-1-t), step))
                for sub in (marks, marks[::2], marks[1::3]):
                    switches = [pt for ((_, old), (pt, new)) in zip(sub, sub[1:])
                                if old != new]
                    for j in (0, 1):
                        chain = switches[j::2]
                        assert all(a[0] < b[0] and a[1] < b[1] and a[2] > b[2]
                                   for a, b in zip(chain, chain[1:]))
                        assert decode(encode(chain, k), k) == chain
                    count += 1
    return count


if __name__ == "__main__":
    p = Fraction(13, 40)
    assert (1-p)**2 * (1-2*p) == Fraction(5103, 32000)
    assert 2*p*p / (1+p) == Fraction(169, 1060) < Fraction(5103, 32000)
    assert 1 - p*p == Fraction(1431, 1600)
    assert 1060**1000 < 2**2649 * 169**1000
    print("path/offset/subsequence tests", test_paths())
    expected = (1, 2, 3, 6, 10, 19, 32, 59, 101, 182, 315, 558, 970, 1700)
    for k, length in enumerate(expected, 1):
        assert longest(k) == length
        assert length**3 <= Fraction(1600, 1431) * Fraction(1060, 169)**k
        if k <= 10:
            assert full_grid(k) == length
        print(k, length)
