"""Exact path-cover, quotient word and descent bounds for the marked ten-site cube."""
from functools import cache
from math import comb, factorial, gcd

CENTER = (894, 508, 504, 944, 224, 448, 392, 769, 16, 374)
EDGES = ((3, 7), (2, 3), (2, 7))


def cube():
    for mask in range(8):
        rows = list(CENTER)
        for bit, (a, b) in enumerate(EDGES):
            if mask & (1 << bit):
                rows[a] ^= 1 << b
                rows[b] ^= 1 << a
        yield tuple(rows)


def covers(rows):
    n = len(rows)
    full = (1 << n) - 1
    ends = [[0] * n for _ in range(full + 1)]
    for v in range(n):
        ends[1 << v][v] = 1
    for mask in range(1, full):
        for v, count in enumerate(ends[mask]):
            if count:
                choices = rows[v] & ~mask
                while choices:
                    bit = choices & -choices
                    ends[mask | bit][bit.bit_length() - 1] += count
                    choices ^= bit
    paths = list(map(sum, ends))
    layer = paths
    totals = [layer[full]]
    for r in range(2, n + 1):
        following = [0] * (1 << n)
        for mask in range(1, full + 1):
            sub = (mask - 1) & mask
            while sub:
                following[mask] += paths[sub] * layer[mask ^ sub]
                sub = (sub - 1) & mask
        layer = following
        totals.append(layer[full])
    return tuple(totals)


def port_words(rows, port):
    n = len(rows)
    full = (1 << n) - 1

    @cache
    def count(left, last, copies):
        if not left and not copies:
            return 1
        following = rows[last] if last < n else full
        total = 0
        if copies and following & (1 << port):
            total = count(left, port, copies - 1)
        choices = left & following
        while choices:
            bit = choices & -choices
            total += count(left ^ bit, bit.bit_length() - 1, copies)
            choices ^= bit
        return total

    return tuple(count(full ^ (1 << port), n, r) for r in range(1, (n - 1) // 2 + 2))


def difference(a, b):
    return tuple(y - x for x, y in zip(a, b))


def ideal(row):
    return gcd(*(factorial(k) * x for k, x in enumerate(row)))


def descent_coefficients(d, n):
    # Coefficient of permutations with j descents in the signed count.
    return [sum(d[r] * comb(n - 1 - j, r - j) for r in range(j, min(n, len(d))))
            for j in range(min(n, len(d)))]


def fixed_sign(v):
    return (v[0] > 2 and min(v) >= 0) or (v[0] < -2 and max(v) <= 0)


def main():
    models = list(cube())
    full = [covers(t) for t in models]
    assert [r[0] for r in full] == [1701, 1647, 1755, 1757, 1755, 1673, 1659, 1633]
    print('full-module ideals C,U,V:', *(ideal(full[i]) for i in [0, 2, 4]))
    for i, j in [(0, 2), (0, 4), (2, 4), (2, 3)]:
        d = difference(full[i], full[j])
        print('full-module difference', i, j, 'ideal', ideal(d), d)
    words = [[port_words(t, p) for p in range(10)] for t in models]
    candidates = []
    branch_count = 0
    for i in range(8):
        for k, edge in enumerate(EDGES):
            j = i ^ (1 << k)
            if i >= j:
                continue
            for p in sorted(set(range(10)) - set(edge)):
                branch_count += 1
                d = difference(words[i][p], words[j][p])
                at_twenty = descent_coefficients(d, 20)
                assert fixed_sign(at_twenty), (i, j, p, at_twenty)
                for n in range(1, 20):
                    if not fixed_sign(descent_coefficients(d, n)):
                        candidates.append((n, i, j, p))
    print('charts:', branch_count, 'small (size, chart) candidates:', len(candidates))
    print('largest size left by descent signs:', max(candidates))
    print('order bound:', 9 + max(c[0] for c in candidates))
    assert branch_count == 96
    assert (9 + max(c[0] for c in candidates)) < 30


if __name__ == '__main__':
    main()
