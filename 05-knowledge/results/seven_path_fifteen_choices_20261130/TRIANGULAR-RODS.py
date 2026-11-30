"""Check the outer arc and the number of fixed paths of Moon interval chains."""
from functools import cache
from math import prod


def widths(total):
    if total == 0:
        yield ()
    for first in range(2, total + 1):
        for tail in widths(total - first):
            yield (first, *tail)


def rows_for(parts):
    last = sum(parts)
    rows = [sum(1 << j for j in range(i + 1, last + 1)) for i in range(last + 1)]
    start = 0
    for part in parts:
        end = start + part
        rows[start] ^= 1 << end
        rows[end] ^= 1 << start
        start = end
    return rows


def path_count(rows):
    @cache
    def rooted(rest, v):
        if not rest:
            return 1
        exits = rest & rows[v]
        result = 0
        while exits:
            bit = exits & -exits
            result += rooted(rest ^ bit, bit.bit_length() - 1)
            exits -= bit
        return result

    full = (1 << len(rows)) - 1
    return sum(rooted(full ^ (1 << i), i) for i in range(len(rows)))


def fixed_paths(rows):
    """Build the first half; reflection and path reversal force the other half."""
    n = len(rows)
    m = n // 2
    @cache
    def extend(mask, previous):
        if not mask:
            final = m if n % 2 else n - 1 - previous
            return (rows[previous] >> final) & 1
        total = 0
        for bit in range(m):
            if mask >> bit & 1:
                for vertex in (bit, n - 1 - bit):
                    if previous == n or rows[previous] >> vertex & 1:
                        total += extend(mask ^ (1 << bit), vertex)
        return total
    return extend((1 << m) - 1, n)


if __name__ == '__main__':
    checked = 0
    for N in range(2, 12):
        for parts in widths(N):
            rows = rows_for(parts)
            old = path_count(rows)
            assert old == prod(2**(d - 1) + 1 for d in parts)
            if parts == parts[::-1]:
                middle = len(parts) // 2
                predicted = prod(2**(d - 1) + 1 for d in parts[:middle])
                if len(parts) % 2 and parts[middle] % 2:
                    predicted *= 1 + 2**((parts[middle] - 1) // 2)
                assert fixed_paths(rows) == predicted
            if len(parts) < 2:
                continue
            rows[0] ^= 1 << N
            rows[N] ^= 1
            new = path_count(rows)
            bound = (prod(2**d - 1 for d in parts) - (-1)**len(parts)) // 2
            assert new - old >= bound
            if len(parts) == 2:
                assert new - old == bound and new == 3 * 2**(N - 2) + 1
            checked += 1
    for p in range(4, 19):
        E = 2**(p-1) * (2**p-1)
        values = [(abs(2**(a+b-1) + 1 + 2**(a-2) + 2**(b-2) - E), a, b)
                  for a in range(2, 2*p+1) for b in range(2, 2*p+1)]
        best = min(d for d, a, b in values)
        assert [(a,b) for d,a,b in values if d == best] == [(p,p)]
        assert best == 2**p + 1
    print(checked, 'outer flips through order twelve; all reflection and midpoint checks passed')
