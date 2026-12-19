"""Finite controls for gilbreath-terminal-parity-spread.md. No dependencies."""

from itertools import accumulate, product
from collections import Counter


def check(test):
    if not test:
        raise AssertionError("failed parity spread check")


def p(mask, x):
    return int((x & mask) == mask)


def lagrange(m, j, x):
    return p(j, x) * p(m - j, m - x)


def ranks(rows):
    pivots = {}
    for x in rows:
        while x:
            key = x.bit_length()
            if key not in pivots:
                pivots[key] = x
                break
            x ^= pivots[key]
    return len(pivots)


def derivative(w):
    return [abs(x - y) for x, y in zip(w, w[1:])]


def coefficients(f):
    a = []
    while f:
        a.append(f[0])
        f = derivative(f)
    return a


def kernel_checks():
    count = active = outside = 0
    for m in range(32):
        for j in range(m + 1):
            for x in range(-64, 65):
                z = lagrange(m, j, x)
                check(z == sum(p(j, k) * p(k, x) for k in range(j, m + 1)) % 2)
                if 0 <= x <= m:
                    check(z == int(x == j))
                for b in (1, 2, 4, 8, 16, 32):
                    v, w = divmod(m, b)
                    h, l = divmod(j, b)
                    q, r = divmod(x, b)
                    top = p(h, q) * p(v - h - int(l > w), v - q - int(r > w))
                    low = p(l, r) * p((w - l) % b, (w - r) % b)
                    check(z == top * low)
                    if z and r <= w:
                        check(r == l)
                        active += 1
                    if z and r > w and r != l:
                        outside += 1
                    count += 1
    check(outside > 0)
    print("kernel-grid tests, active transfers, outside failures", count, active, outside)


def grid_checks():
    # Evaluate a polynomial independently by its Newton coefficients.
    # For each cut, split the observed support at every possible vertical
    # boundary. Use high quotients below it, low residues above it.
    cases = grids = 0
    for m in range(10):
        for word in product((0, 1), repeat=m + 1):
            coeff = coefficients(list(word))
            actual = [sum(c * p(k, x) for k, c in enumerate(coeff)) % 2
                      for x in range(-80, 81)]
            for b in (2, 4, 8, 16):
                for offset in (0, b // 2, b - 1):
                    rows = [sum(actual[80 + q * b + r - offset] << r
                                for r in range(b)) for q in range(-4, 5)]
                    rank = ranks(rows)
                    for cut in range(0, m // b + 2):
                        high = {j // b for j, bit in enumerate(word) if bit and j // b < cut}
                        low = {j % b for j, bit in enumerate(word) if bit and j // b >= cut}
                        check(rank <= 8 * len(high) + 4 * len(low))
                        cases += 1
                    grids += 1
    print("translated grids, mixed covers", grids, cases)


def orientations(steps):
    words = list(product((0, 1), repeat=2))
    for a, b in zip(steps, steps[1:]):
        words = [w + (z,) for w in words for z in (0, 1)
                 if abs((3 * a + w[-1] - w[-2]) -
                        (3 * b + z - w[-1])) % 3 == 1]
    return words


def family_checks():
    check(orientations([2, 1, 2, 2, 2, 1, 2]) == [(1, 1, 0, 0, 1, 1, 0, 0)])
    # The shorter bin prefix need not pin.
    check(len(orientations([2, 1, 2, 2])) == 2)
    families = routes = 0
    for m in (8, 16, 32):
        for choices in product((0, 1), repeat=m // 4 - 2):
            pulses = [1, 1, *choices, 0]
            g = [x for t in pulses for x in (6, 2 if t else 5, 6, 7)][:m + 2]
            bins = [x for t in pulses for x in (2, 1 if t else 2, 2, 2)][:m + 2]
            z = tuple(([1, 1, 0, 0] * (len(pulses) + 1))[:m + 3])
            check(orientations(bins) == [z])
            check(g == [3 * d + b - a for d, a, b in zip(bins, z, z[1:])])
            tri = [g]
            while len(tri[-1]) > 1:
                tri.append(derivative(tri[-1]))
            check(tri[-1] == [3])
            path = [3]
            i = 0
            for line in tri[-2::-1]:
                i += int(line[i] < line[i + 1])
                path.append(line[i])
            check(path[::-1] == [6, 4] + [3] * m)
            js = [4 * j for j, t in enumerate(pulses) if t]
            for j, following in zip(js, js[1:] + [m + 1]):
                L = following - j - 2
                check(g[j + 1:j + 3] == [2, 6])
                check(tri[1][j + 1] == 4)
                check(all(tri[1 + t][j + 1] == 3 for t in range(1, L + 1)))
                routes += 1
            families += 1
    print("hostile words, free routes", families, routes)


def small_source_checks():
    # u = 5, six positive gaps. Occupied offsets modulo 3 and 5 must
    # miss a residue, with any translation permitted independently.
    counts = Counter()
    for g in product(range(1, 13), repeat=6):
        offsets = tuple(accumulate(g, initial=0))
        if any(len({x % p for x in offsets}) == p for p in (3, 5)):
            continue
        tri = [g]
        for _ in range(4):
            tri.append(derivative(tri[-1]))
        if sorted(tri[-1]) != [1, 4]:
            continue
        j = tri[-1].index(4)
        i = j
        heights = [4]
        for row in tri[-2::-1]:
            i += int(row[i + 1] > row[i])
            heights.append(row[i])
        source = heights[-1]
        if source > 7:
            continue
        heights.reverse()
        r = heights.index(4)
        first = heights[1]
        counts[(source, first, r)] += 1
        check((source, first, r) in ((6, 4, 1), (6, 5, 2), (6, 5, 3),
                                     (7, 4, 1), (7, 5, 2)))
        check(all(x % 4 == 0 for x in tri[r][j:j + 5 - r]))
        if r == 3:
            check(any(tuple(g[k:k + 3]) in ((6, 6, 1), (1, 6, 6))
                      for k in range(j, j + 3)))
    check(len(counts) == 5)
    print("small winner cases, (seed, first height, date of four)",
          sum(counts.values()), sorted(counts.items()))


if __name__ == "__main__":
    kernel_checks()
    grid_checks()
    family_checks()
    small_source_checks()
