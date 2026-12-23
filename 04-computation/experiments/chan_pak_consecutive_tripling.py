"""Ordinary path-count checks for the two fresh vertices, shared-apex triangle grammar."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from subprocess import check_output
import sys


def opposite(t):
    return tuple(row ^ ((1 << len(t)) - 1) ^ (1 << i) for i, row in enumerate(t))


def right(t, z):
    n = len(t)
    return tuple(row | 1 << n | (i != z) << (n + 1)
                 for i, row in enumerate(t)) + (1 << (n+1), 1 << z)


@lru_cache(maxsize=8192)
def paths(t):
    # Each stored row enumerates possible predecessors of a path endpoint.
    pred = opposite(t)
    n = len(t)
    counts = [[0]*n for _ in range(1 << n)]
    for mask in range(1, 1 << n):
        bits = mask
        while bits:
            bit = bits & -bits
            last = bit.bit_length() - 1
            prev = mask ^ bit
            candidates = pred[last] & prev
            total = int(prev == 0)
            while candidates:
                start = candidates & -candidates
                total += counts[prev][start.bit_length()-1]
                candidates -= start
            counts[mask][last] = total
            bits -= bit
    return sum(counts[-1])


def template(m):
    # z, x, y and m vertices of a transitive terminal interval.
    n = m+3
    return (6,) + tuple((1 << n) - (1 << (i+1)) + (i >= 3) for i in range(1, n))


def basic():
    for m in range(1, 7):
        w = template(m)
        a = right(w, 0)
        b = opposite(right(opposite(a), 1))
        assert (paths(w), paths(a), paths(b)) == (
            3*2**m-1, 9*2**m+1, 27*2**m+5)
        if m == 1:
            assert paths(opposite(right(opposite(a), 0))) == 61
    cycle = (2, 4, 1)
    a = right(cycle, 0)
    assert (paths(a), paths(right(a, 0))) == (9, 31)
    print("Formulas and both short exceptions verified")


def strong_representatives(n):
    for word in check_output(["gentourng", "-cq", str(n)], text=True).splitlines():
        rows = [0]*n
        for bit, (i, j) in zip(word, combinations(range(n), 2)):
            if bit == '0':
                i, j = j, i
            rows[i] |= 1 << j
        yield tuple(rows)


def census(n):
    found = Counter()
    # The first step can be taken on the right, by converse of the input.
    for t in strong_representatives(n):
        for z in range(n):
            a = right(t, z)
            first = paths(a) - 3*paths(t)
            if first not in (0, 2, 4):
                continue
            for side, u in [('R', a), ('L', opposite(a))]:
                for j in range(n+2):
                    second = paths(right(u, j)) - 3*paths(a)
                    if second in (2, 4):
                        found[(paths(t), first, side, second)] += 1
                        if n >= 5:
                            assert first == 4 and second == 2 and side == 'L'
                            assert paths(t) == 3*2**(n-3)-1
                            order = [z] + sorted((i for i in range(n) if i != z),
                                key=lambda i: -(t[i] & ~(1 << z)).bit_count())
                            relabeled = tuple(sum(1 << k for k, w in enumerate(order)
                                                  if t[v] >> w & 1) for v in order)
                            assert j == order[1] and relabeled == template(n-3)
    if n >= 5:
        assert sum(found.values()) == 1
    print(n, sorted(found.items()))


if __name__ == '__main__':
    basic()
    if '--census' in sys.argv:
        for size in range(3, 8):
            census(size)
