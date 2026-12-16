"""Actual prime twins, exact inversion on formal paths and the Nim read."""
from itertools import combinations, product
from gilbreath_twin_path import diff, primes


def ratios(p):
    return tuple(pow(b * pow(a, -1, 64), 4, 64) for a, b in combinations(p, 2))


def trace(g):
    rows = [g]
    while len(rows[-1]) > 1:
        rows.append(diff(rows[-1]))
    left = 0
    payments, directions = [], []
    for row in rows[-2::-1]:
        a, b = row[left:left+2]
        assert a != b
        payments.append(min(a, b))
        directions.append(int(a > b))
        left += int(b > a)
    return g[left], rows[-1][0], directions[::-1], payments[::-1]


def delayed(m, d, apex):
    h = apex
    e = list(m)
    for i in reversed(range(len(m))):
        if i+1 < len(m) and d[i] != d[i+1]:
            e[i] += h
        h += m[i]
    return e


def compare(start, g, length, expected):
    q = primes(start, start+2*sum(g))
    assert [(b-a)//2 for a, b in zip(q, q[1:])] == g
    source, apex, d, m = trace(g[-length:])
    assert (source, apex, d, m) == expected
    e = delayed(m, d, apex)
    print(start, source, apex, d, m, e)
    return q, e


def read_from_carries(g):
    # Use only the top second bits and the comparison at opposite parities.
    row = g
    marks = []
    while len(row) > 1:
        marks.append([((a ^ b) & min(a, b)) & 1 for a, b in zip(row, row[1:])])
        row = diff(row)
    n = len(g)-1
    bit = sum((g[i] >> 1) & 1 for i in range(n+1) if (i & n) == i)
    for layer in marks:
        t = len(layer)-1
        bit += sum(x for i, x in enumerate(layer) if (i & t) == i)
    return bit & 1


def check_small():
    count = 0
    for n in range(1, 7):
        for d in product((0, 1), repeat=n):
            turns = [i for i in range(n-1) if d[i] != d[i+1]]
            for m in product((0, 1, 2), repeat=n):
                apex = 2
                e = delayed(m, d, apex)
                for i in range(n):
                    sign = [1 if x == d[i] else -1 for x in d[i:]]
                    assert sum(x*y for x, y in zip(sign, e[i:])) == (
                        sum(m[j] for j in range(i, n) if d[j] == d[i])
                        + apex*(d[i] != d[-1]))
                for a, b in zip(turns, turns[1:]):
                    assert m[a] == e[a]-e[b]-sum(e[a+1:b])
                if turns:
                    k = turns[-1]
                    assert e[k]-sum(e[k+1:]) == m[k]+apex
                count += 1
    cases = 0
    for n in range(1, 8):
        for g in product(range(1, 5), repeat=n):
            row = list(g)
            while len(row) > 1:
                row = diff(row)
            assert read_from_carries(g) == (row[0] >> 1) & 1
            cases += 1
    print("formal paths and carry cones", count, cases)


if __name__ == "__main__":
    d = [1]*6+[0]
    a, x = compare(63045509, [1,8,1,2,3,4,2,9], 8,
                   (8, 2, d, [1,1,0,0,1,2,1]))
    b, y = compare(74063789, [1,8,1,2,3,4,2,1], 8,
                   (8, 4, d, [1,1,0,0,1,0,1]))
    assert x == y == [1,1,0,0,1,5,1] and ratios(a) == ratios(b)
    assert all((9*u-v) % 16 == 0 for u,v in zip(a,b))
    d = [0,1,0,0,1]
    a, x = compare(33279277, [5,3,18,10,5,1,6,5,7], 6,
                   (6, 3, d, [1,1,1,0,0]))
    b, y = compare(758020541, [13,3,2,10,5,1,6,5,15], 6,
                   (6, 1, d, [1,1,1,0,2]))
    assert all((u-v) % 16 == 0 for u,v in zip(a,b))
    assert a[-1]-a[0] == b[-1]-b[0] == 120 and ratios(a) == ratios(b)
    check_small()

