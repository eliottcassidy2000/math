"""Nim-weight path charging, sparse top errors and isolated modular peaks."""
from itertools import product
from math import comb, gcd
from random import Random


def dyadic_above(d):
    return 1 << d.bit_length()


def code_bound(d, s=1):
    """Minimize a valid upper bound over block lengths and light-address cutoffs."""
    n = dyadic_above(d)
    best = 1 << d
    for k in range(1, n.bit_length()):
        b = n >> k
        if s * (1 << k) >= d:
            continue
        light = 0
        for h in range(1, k+1):
            light += comb(k, h-1)
            limit = s * (2*n//h + b*light)
            if limit * 2 >= n:
                continue
            value = sum(comb(n, j) for j in range(limit+1)) << (s * (1 << k))
            best = min(best, value)
    return best


def charge(path, offset, b):
    """Chronological increasing x/y steps. Pulse enters from an offset left edge."""
    n = dyadic_above(len(path))
    x, y = offset, -offset
    marked = []
    for t, step in enumerate(path, 1):
        x += step
        y += 1-step
        if min(x, y) >= 0 and not (x & y):
            marked.append((t, step))

    def walk(items, lo, size, weight):
        if not items:
            return 0, 0
        if size == b:
            x_count = sum(v for _, v in items)
            return weight * min(x_count, len(items)-x_count), 0
        mid = lo + size//2
        left = [(t, v) for t, v in items if t < mid]
        right = [(t, v) for t, v in items if t >= mid]
        fork = int(bool(left and right))
        cost_l, bound_l = walk(left, lo, size//2, weight + fork)
        cost_r, bound_r = walk(right, mid, size//2, weight)
        toll = right[0][0] - mid + 1 if fork else 0
        return cost_l + cost_r, bound_l + bound_r + toll

    cost, bound = walk(marked, 0, n, 0)
    assert cost <= bound <= n  # each toll can include the first marked time itself
    return cost


def triangle(row):
    while row:
        yield row
        row = [abs(a-b) for a, b in zip(row, row[1:])]


def paths(bits):
    """Maximum number of backward paths for the whole tape, by depth."""
    weights = [1] * len(bits)
    for row in triangle(bits):
        yield weights
        weights = [(a+b if mark else max(a, b))
                   for a, b, mark in zip(weights, weights[1:],
                                         [x ^ y for x, y in zip(row, row[1:])])]


def spike_majorant(d):
    """F on the quadrant. Exterior leaves have unit weight."""
    a = [1]
    for t in range(1, d+1):
        a = [a[0]+1] + [
            (max(x, y) if i & (t-i) else x+y)
            for i, (x, y) in enumerate(zip(a, a[1:]), 1)
        ] + [a[-1]+1]
    return max(a)


def check_modular(word, d, m, b):
    """Use the sharper exact comparison count for a single peak."""
    assert m > b * max(spike_majorant(t) for t in range(d+1))
    big = [j for j, g in enumerate(word) if g > b]
    assert all(j-i > d for i, j in zip(big, big[1:]))
    cut = list(triangle(word))[d]
    if gcd(*cut) % m:
        return False
    adjusted = [g % m for g in word]
    assert not any(x & 1 for x in list(triangle(adjusted))[d])
    for j, x in enumerate(cut):
        coeff = [(i, word[i]//m) for i in big if j <= i <= j+d and
                 ((i-j) & ~(d)) == 0]
        assert x == m*sum(q for i, q in coeff)
    for i in big:
        if d <= i < len(word)-d:
            assert word[i] % m <= d*b
    return True


def main():
    tests = 0
    for length in range(1, 11):
        for path in product((0, 1), repeat=length):
            for offset in range(-sum(path), length-sum(path)+1):
                for b in (1, 2, 4):
                    if b <= dyadic_above(length):
                        charge(path, offset, b)
                        tests += 1
    print("charging cases", tests)
    rng = Random(3090)
    for _ in range(2000):
        d = rng.randrange(20, 513)
        charge([rng.randrange(2) for _ in range(d)], rng.randrange(-20, 21),
               1 << rng.randrange(5))
        size = rng.randrange(2, 28)
        h = rng.randrange(6, 200)
        tape = [rng.randrange(h+1) for _ in range(size)]
        bits = [int(2*x > h) for x in tape]
        m = max(min(x, h-x) for x in tape)
        for readings, labels, bounds in zip(triangle(tape), triangle(bits), paths(bits)):
            assert all(abs(x-h*l) <= m*w for x, l, w in zip(readings, labels, bounds))
    print("random paths and integer comparisons", 2000)
    count = nonzero = 0
    for d in range(1, 6):
        m = 31
        for rest in product((0, 1), repeat=2*d):
            for g in range(m, m+d+1):
                tape = list(rest[:d]) + [g] + list(rest[d:])
                if check_modular(tape, d, m, 1):
                    count += 1
                    assert max(list(triangle(tape))[d]) == m
        for i in range(2**d):
            part = [m + (i % (d+1))] + [(i >> j) & 1 for j in range(d)]
            word = part + [2*m] + part[1:]
            nonzero += check_modular(word, d, m, 1)
    print("divisible single and double peaks", count, nonzero)
    for d in (16, 32, 64, 128, 256, 512, 1024):
        w = spike_majorant(d)
        assert w <= code_bound(d)
        print("depth and exact maximum path-count bit length", d, w.bit_length())


if __name__ == "__main__":
    main()
