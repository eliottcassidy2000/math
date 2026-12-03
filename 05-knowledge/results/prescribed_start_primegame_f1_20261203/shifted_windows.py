"""Decide every nonnegative translation at the indicated square-sum orders."""
from functools import lru_cache
from math import isqrt


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def adjacency(n, offset):
    rows = [0] * n
    for i in range(n):
        for j in range(i):
            value = 2 * offset + 2 + i + j
            if isqrt(value) ** 2 == value:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
    return rows


def admits(rows, cycle):
    n = len(rows)
    full = (1 << n) - 1
    degrees = [row.bit_count() for row in rows]
    leaves = [i for i in range(n) if degrees[i] == 1]
    if min(degrees) == 0 or len(leaves) > (0 if cycle else 2):
        return False
    starts = [degrees.index(min(degrees))] if cycle else (leaves[:1] or range(n))
    for start in starts:
        @lru_cache(None)
        def search(end, unused):
            if not unused:
                return not cycle or bool(rows[end] & (1 << start))
            choices = rows[end] & unused
            if not choices:
                return False
            residual = unused | (1 << end)
            # Any unused leaf in the residual path must be the final vertex.
            forced_last = [i for i in vertices(unused)
                           if (rows[i] & residual).bit_count() <= 1]
            if len(forced_last) > 1:
                return False
            if cycle and forced_last and not (rows[start] & (1 << forced_last[0])):
                return False
            return any(search(i, unused ^ (1 << i))
                       for i in sorted(vertices(choices), key=lambda v: (rows[v] & unused).bit_count()))
        if search(start, full ^ (1 << start)):
            return True
    return False


def offsets(n):
    # Three square levels are necessary, and their span bounds the smallest root.
    root_limit = (n - 2) // 2 - 1
    last = (root_limit ** 2 - 3) // 2 if root_limit >= 2 else -1
    path, cycle = [], []
    for offset in range(last + 1):
        rows = adjacency(n, offset)
        if admits(rows, True):
            cycle.append(offset)
            path.append(offset)
        elif admits(rows, False):
            path.append(offset)
    return path, cycle


if __name__ == '__main__':
    for n in (15, 21, 23, 24, 25, 31, 32):
        paths, cycles = offsets(n)
        print(n, 'path', paths, 'cycle', cycles, flush=True)
