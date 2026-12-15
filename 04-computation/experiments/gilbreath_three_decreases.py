"""Fixed-depth packet calculation and the two residue tests on three decreases."""
from itertools import combinations, product
from math import gcd, lcm
from gilbreath_nested_intervals import greedy, schedule, triangle, check


def packets():
    # The prefactor is irrelevant to growth. Use 2 to make all labels odd.
    n = 0
    for R in range(10):
        offsets = tuple(2*(R+4)**i for i in range(13))
        for hits in combinations(offsets, R+3):
            row = tuple((b-a)//2 for a, b in zip(hits, hits[1:]))
            for d, y in enumerate(triangle(row)[:-1]):
                check(len(y) >= 2 and all(b >= (R+3-d)*a > 0
                                          for a, b in zip(y, y[1:])), R, hits, d)
            n += 1
    print("geometric subsets", n)
    # Simulate the common residue packets. The first exit can depend on m.
    # Last labels of the first packet and first labels of the last suffice.
    n = 0
    for cap in range(2, 11):
        L = lcm(*range(2, cap+1))
        for bridge in product(range(1, 8), repeat=3):
            gap = (-1-sum(bridge)) % L or L
            x = (L,)*6 + bridge + (gap,) + (L,)*6
            for d, row in enumerate(triangle(x)[:6]):
                delta = gcd(*(b-a for a, b in zip(row, row[1:])))
                check(gcd(delta, L) == 1, cap, x, d, row)
            n += 1
    print("bridges", n)


def profiles():
    n = nonunit = zero = 0
    for length in range(5, 9):
        for tail in product(range(1, 9), repeat=length-3):
            x = (1, 1, 2) + tail
            rows = triangle(x)
            h = rows[-1][0]
            if h < 2 or max(y[0] for y in rows[:-1]) > 1:
                continue
            path = greedy(rows)
            if len(schedule(path)) != 4:
                continue
            s = max(i for i, y in enumerate(rows[:-1]) if y[0])
            K = path[1][0]
            a = path[0][0] - K
            J = h+1
            b = K-J
            u = next(i for i, p in enumerate(path) if p[0] == J)
            check(1 < u <= s and a > 0 and b > 0, x, path)
            i = path[u-1][1]
            check(all((g-a) % K == 0 for g in x[i:i+u]), x, path)
            check(all((v-b) % J == 0 for v in rows[u-1][length-1-s:]), x, path)
            n += 1
            nonunit += b > 1
            zero += b % J == 0
    check(0 < zero < nonunit < n)
    print("three decreases, second >1, second divisible by h+1", n, nonunit, zero)


if __name__ == '__main__':
    packets()
    profiles()
