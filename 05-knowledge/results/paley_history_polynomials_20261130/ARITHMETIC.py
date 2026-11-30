"""Exact bivariate odd-cycle packing checks for independently rotating blocks."""
from collections import Counter
from functools import cache
from math import gcd
from itertools import combinations


def expanded(widths, arcs):
    labels = [(i, v) for i, width in enumerate(widths) for v in range(width)]
    rows = []
    for i, a in labels:
        row = 0
        for j, (k, b) in enumerate(labels):
            adjacent = ((k == i and 0 < (b - a) % widths[i] <= widths[i] // 2)
                        or (k != i and (i, k) in arcs))
            row |= int(adjacent) << j
        rows.append(row)
    return rows


def packing(rows):
    n = len(rows)
    universe = (1 << n) - 1
    cycles = [0] * (universe + 1)
    for root in range(n):
        @cache
        def paths(mask, end):
            if mask == 1 << root:
                return int(end == root)
            prefix = mask ^ (1 << end)
            if end == root:
                return 0
            return sum(paths(prefix, last) for last in range(root, n)
                       if (prefix >> last) & (rows[last] >> end) & 1)

        for mask in range(1 << root, universe + 1, 2 << root):
            size = mask.bit_count()
            if size >= 3 and size % 2:
                cycles[mask] = sum(paths(mask, end) for end in range(root + 1, n)
                                   if (mask >> end) & (rows[end] >> root) & 1)
        paths.cache_clear()

    @cache
    def covers(mask):
        if not mask:
            return {0: 1}
        counts = Counter()
        first = mask & -mask
        remaining = mask ^ first
        subset = remaining
        while subset:
            cycle = subset | first
            if cycles[cycle]:
                for degree, count in covers(mask ^ cycle).items():
                    counts[degree + 1] += cycles[cycle] * count
            subset = (subset - 1) & remaining
        return counts

    terms = Counter()
    for mask in range(universe + 1):
        for cycles_used, count in covers(mask).items():
            terms[mask.bit_count(), cycles_used] += count
    return terms


def triangle_check(widths):
    base = {(0, 1), (0, 2), (1, 2)}
    delta = packing(expanded(widths, base ^ {(0, 2), (2, 0)}))
    delta.subtract(packing(expanded(widths, base)))
    divisor = gcd(*[v for v in delta.values() if v])
    print(widths, "bivariate content", divisor, "three-vertex term", delta[3, 1])
    if len(set(widths)) > 1:
        assert divisor == delta[3, 1] == widths[0] * widths[1] * widths[2]
    else:
        p = widths[0]
        expected = Counter({(3 * p, p): p*p, (3 * p, 1): -p*p})
        delta.subtract(expected)
        assert all(v % p**3 == 0 for v in delta.values())


def four_block_check():
    pairs = tuple(combinations(range(4), 2))
    # The four ordinary tournament isomorphism classes of order four.
    for flipped in ((), ((0, 2),), ((1, 3),), ((0, 3),)):
        arcs = set(pairs)
        for a, b in flipped:
            arcs ^= {(a, b), (b, a)}
        triangles = sum(all(sum((a,b) in arcs for b in vertices) == 1
                            for a in vertices)
                        for vertices in combinations(range(4), 3))
        delta = packing(expanded((3,)*4, arcs))
        delta.subtract(packing(expanded((3,)*4, set(pairs))))
        for (used, cycles), count in packing(expanded((3,), set())).items():
            delta[used+9, cycles+3] -= 9 * triangles * count
            delta[used+9, cycles+1] += 9 * triangles * count
        assert all(v % 27 == 0 for v in delta.values())
        print("four blocks", flipped, "cyclic triples", triangles, "passed")


def diagonal_check(arcs):
    width = 3
    rows = expanded((width,)*3, arcs)
    steps = [i // width * width + (i+1) % width for i in range(len(rows))]
    cycles = set()

    def visit(root, path, seen):
        last = path[-1]
        if len(path) >= 3 and len(path) % 2 and rows[last] >> root & 1:
            cycles.add(path)
        for new in range(root+1, len(rows)):
            if rows[last] >> new & 1 and not seen >> new & 1:
                visit(root, path + (new,), seen | 1 << new)

    def rotated(cycle):
        image = tuple(steps[v] for v in cycle)
        start = image.index(min(image))
        return image[start:] + image[:start]

    for root in range(len(rows)):
        visit(root, (root,), 1 << root)
    masks = []
    while cycles:
        cycle = next(iter(cycles))
        orbit = []
        while cycle not in orbit:
            orbit.append(cycle)
            cycles.remove(cycle)
            cycle = rotated(cycle)
        vertices = [v for member in orbit for v in member]
        if len(set(vertices)) == len(vertices):
            masks.append(sum(1 << v for v in vertices))
    counts = Counter({0: 1})
    for mask in masks:
        for occupied, count in list(counts.items()):
            if not occupied & mask:
                counts[occupied | mask] += 2 * count
    base = packing(expanded((1,1,1), arcs))
    hamilton = sum((2**degree) * count for (_,degree), count in base.items())
    assert sum(counts.values()) == 27 * hamilton
    print("diagonal fixed colored", sum(counts.values()), "quotient height", hamilton)


if __name__ == "__main__":
    triangle_check((3, 3, 3))
    triangle_check((1, 3, 5))
    triangle_check((1, 3, 7))
    four_block_check()
    diagonal_check({(0,1), (1,2), (2,0)})
    diagonal_check({(0,1), (1,2), (0,2)})
