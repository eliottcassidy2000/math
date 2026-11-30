"""Exact small-section checks for affine quotients of the first blue gate."""

from collections import Counter
from itertools import combinations, permutations, product
from math import comb


def arc(i, j):
    return j == i + 1 or j < i - 1


def packing_poly(vertices):
    # Enumerate actual directed odd cycles, fixing the minimum to remove rotation.
    supports = []
    for length in range(3, len(vertices) + 1, 2):
        for subset in combinations(range(len(vertices)), length):
            start, *others = subset
            for order in permutations(others):
                chain = (start,) + order + (start,)
                if all(arc(vertices[i], vertices[j]) for i, j in zip(chain, chain[1:])):
                    supports.append(sum(1 << v for v in subset))
    packs = Counter({(0, 0): 1})
    for support in supports:
        for (used, size), count in list(packs.items()):
            if not used & support:
                packs[used | support, size + 1] += count
    coeff = Counter()
    for (_, size), count in packs.items():
        coeff[size] += count
    return coeff


def evaluation(q, d, t):
    linear = [1]
    for length in range(1, q + 1):
        rest = sum(linear[length - r] for r in range(3, length + 1, 2))
        linear.append(d * linear[-1] + t * d * rest)
    cross = sum((r - 1) * linear[q - r] for r in range(3, q + 1, 2))
    return linear[q] + t * (d - 1) * cross


def check_margins(n):
    for a in range(1, n):
        fibres = {}
        for x in range(n):
            fibres.setdefault((7 + a * x) % n, []).append(x)
        q = len(fibres)
        d = n // q
        blocks = list(fibres.values())
        for i, j in combinations(range(q), 2):
            margin = sum(2 * arc(x, y) - 1 for x in blocks[i] for y in blocks[j])
            size = 3 * d - 2 if (i, j) == (0, q - 1) else d
            assert margin == (size if arc(i, j) else -size)


def check_centered(n):
    orbit = []
    t = 1
    while not orbit or t != 1:
        orbit.append(t)
        t = t * pow(2, -1, n) % n
    if n == 3:
        return
    seen = {}
    for t in orbit:
        for sign in (-1, 1):
            h = n // 2
            labels = [(3 * t * x + sign * t) % n for x in range(-h, h + 1)]
            readout = Counter()
            for i, j in combinations(range(n), 2):
                a, b = labels[i], labels[j]
                if a != b:
                    readout[min(a, b), max(a, b)] += (2 * arc(i, j) - 1) * (1 if a < b else -1)
            plus = tuple(sorted(readout.items()))
            minus = tuple((edge, -weight) for edge, weight in plus)
            signature = min(plus, minus)
            center = sign * t % n
            step = min((3 * t) % n, (-3 * t) % n)
            assert seen.setdefault(signature, (center, step)) == (center, step)
    assert len(seen) == len(orbit) * (1 if n - 1 in orbit else 2)


def check_sections(q, d):
    n = q * d
    counts = Counter()
    poly = Counter()
    path_orders = [p for p in permutations(range(q))
                   if all(arc(x, y) for x, y in zip(p, p[1:]))]
    lifts = Counter()
    cut_counts = Counter()
    for sheets in product(range(d), repeat=q):
        vertices = [i + q * s for i, s in enumerate(sheets)]
        cutmask = sum(1 << i for i in range(q)
                      if vertices[(i + 1) % q] != vertices[i] + 1)
        cut_counts[cutmask] += 1
        section = packing_poly(vertices)
        poly.update(section)
        counts[sum(v * 2**k for k, v in section.items())] += 1
        for p in path_orders:
            if all(arc(vertices[x], vertices[y]) for x, y in zip(p, p[1:])):
                lifts[p] += 1
    for mask in range(1 << q):
        k = mask.bit_count()
        expected = 0
        if k:
            expected = (d - 1) * ((d - 1)**k - (-1)**k) // d
            if mask & (1 << (q - 1)):
                expected += (d - 1)**(k - 1)
        assert cut_counts[mask] == expected
    for p in path_orders:
        expected = comb(q + d - 1, q)
        pos = p.index(q - 1)
        if pos + 1 < q and p[pos + 1] == 0:
            i = pos + 1
            expected += (comb(d + q - 1, q - 1) - comb(d + i - 1, i - 1)
                         - comb(d + q - i - 1, q - i - 1))
        assert lifts[p] == expected
    for t in range(q // 3 + 1):
        assert sum(v * t**k for k, v in poly.items()) == evaluation(q, d, t)
    levels = sorted(counts.items(), reverse=True)
    assert levels[0][1] == n - q + 1
    if q >= 5 and d >= 2:
        assert levels[1][1] == d * (n - q + 2) - 2 * (n - q + 1)
    print(f"q={q}, d={d}  heights {dict(levels)}  packing coefficients {dict(poly)}")


if __name__ == "__main__":
    for n in range(3, 54, 2):
        check_margins(n)
        if n <= 33:
            check_centered(n)
    for case in ((3, 1), (3, 3), (3, 5), (5, 1), (5, 3), (5, 5), (7, 1), (7, 3)):
        check_sections(*case)
