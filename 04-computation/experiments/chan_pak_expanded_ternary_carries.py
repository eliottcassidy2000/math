"""Exact checks for ternary carries with an admissible multiple of three."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product


def check(ok):
    if not ok:
        raise ArithmeticError('ternary carry check failed')


def binary(x):
    return bin(x)[2:]


def bar(w):
    return w[::-1].translate(str.maketrans('10', '01'))


def G(w):
    p, h = 0, 1
    for bit in w:
        if bit == '0':
            h += p + (p & 1)
        p = 2 * p + int(bit)
    return h


def paths(blocks):
    # Independently split a path at the apex. Each side crosses blocks
    # in ordinal order. A two-bit label is a directed 3-cycle, with
    # apex wins against precisely the first int(label,2) vertices.
    ways = Counter({(True, False): 1})
    for name in blocks:
        n, beaten = (1 if len(name) == 1 else 3), int(name, 2)
        out = Counter()
        for p in permutations(range(n)):
            for k in range(n + 1):
                left, right = p[:k], p[k:]
                if any((y - x) % 3 != 1 for side in (left, right)
                       for x, y in zip(side, side[1:])):
                    continue
                for (enter, first), v in ways.items():
                    if right and not first and right[0] >= beaten:
                        continue
                    out[(left[-1] >= beaten if left else enter,
                         first or bool(right))] += v
        ways = out
    return ways[True, True] + ways[True, False]


# Each entry gives left prefix, reverse complement prefix, and the
# edits (correction, side, position). Position -1 prepends a zero.
ROWS = (
    ('100', '1010', ((-2, 0, 0), (0, 0, -1), (2, 1, 1))),
    ('100', '11', ((-2, 0, 0), (0, 0, -1), (2, 1, -1))),
    ('1011', '11', ((0, 0, -1), (2, 1, -1), (4, 0, 1))),
)


def triple(w, row):
    a, b, edits = ROWS[row]
    check(w.startswith(a) and bar(w).startswith(b) and len(w) >= len(a) + len(b))
    h = G(w)
    check(paths(w) == h)
    counts = []
    for d, side, i in edits:
        s = bar(w) if side else w
        if i == -1:
            s, i = '0' + s, 0
        check(s[i:i + 2] in ('01', '10'))
        c = paths(list(s[:i]) + [s[i:i + 2]] + list(s[i + 2:]))
        check(c == 3 * h + d)
        counts.append(c)
    check(counts == list(range(counts[0], counts[0] + 6, 2)))
    return counts


def words(n):
    for size in range(n + 1):
        yield from map(''.join, product('01', repeat=size))


def intervals():
    intervals = []
    for i, (a, b, _) in enumerate(ROWS):
        m, n = int(a, 2), int(b, 2)
        den = 2 ** (len(a) + len(b))
        intervals.append((Q(m * n, den), Q((m + 1) * (n + 1), den)))
        for w in words(5):
            triple(a + w + bar(b), i)
    check(intervals == [(Q(5, 16), Q(55, 128)), (Q(3, 8), Q(5, 8)),
                        (Q(33, 64), Q(3, 4))])
    print('Product ranges', intervals)


def D(x, y):
    return G(binary(x)) - x + G(binary(y))


def pollock():
    # a, r, s, row index, use reverse complement for the endpoint check
    for a, r, s, row, flip in (
            (3, 532723, 1258165, 2, True),
            (10, 3268491, 7761181, 0, True),
            (31, 631909583, 375805273, 1, False)):
        x, y, u, v = 5*r, 7*s-1, 7*r, 5*s-1
        f = 45 * a * (3*a + 1) // 2 - 1
        check(r % 2 == s % 2 == 1)
        check(binary(x).startswith(binary(192*a + 74)))
        check(binary(y).startswith(binary(320*a + 115)))
        check(D(x, y) - D(u, v) == f)
        print('a, F, D1, D2', a, f, D(x, y), D(u, v))
        for w in words(8):
            g = G(binary(x) + w + bar(binary(y)))
            h = G(binary(u) + w[::-1] + bar(binary(v)))
            z, t = int('0' + w, 2), int('0' + w[::-1], 2)
            check(g - h - f == (r + s) * (7*z - 5*t))
        for m in range(1, 11):
            seen = set()
            for half in map(''.join, product('01', repeat=(m+1)//2)):
                bits = half + half[:m//2][::-1]
                z = 35 * sum(int(t) * 8**j for j, t in enumerate(bits))
                w = format(z, '0%db' % (3*m + 3))
                check(7*z == 5*int(w[::-1], 2))
                p = binary(x) + w + bar(binary(y))
                q = binary(u) + w[::-1] + bar(binary(v))
                h = G(q)
                check(paths(p) - f == h)
                triple(bar(q) if flip else q, row)
                seen.add(h)
            check(len(seen) == 2 ** ((m+1)//2))


def depth():
    h = '10110011000'
    check(G(h) == 1291)
    children = ['1001001110100', '1000111100100', '1000001001000']
    check(triple(h, 2) == list(map(G, children)))
    leaves = [k for w in children for k in triple(w, 1)]
    check(leaves == list(range(11617, 11634, 2)))
    print('Two-step counts', leaves)
    chain = [
        ('1011100', 2), ('100011100', 1), ('1011111000', 2),
        ('100100100100', 1), ('10001100101010', 0),
        ('101110111111100', 2), ('10000101000101100', 1),
        ('101101111001000100', 2), ('10001010110000100100', 1),
        ('101110111010000110000', 2),
    ]
    hs = [G(w) for w, _ in chain] + [4391775]
    for (w, row), k in zip(chain, hs[1:]):
        check(k in triple(w, row))
    print('Ten steps', hs)


if __name__ == '__main__':
    intervals()
    pollock()
    depth()
