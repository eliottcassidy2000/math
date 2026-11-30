"""Count Hamilton paths in all completions of the five Paley stars."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations

P = 11
R = (1, 3, 4, 5, 9)
pairs = list(combinations(R, 2))
labels = [sum(pair) % P for pair in pairs]
assert sorted(labels) == list(range(1, P))
arcs = list(combinations(range(len(pairs)), 2))
free = [(i, j) for i, j in arcs if set(pairs[i]).isdisjoint(pairs[j])]
assert len(free) == 15

def points_to(x, y):
    return (y - x) % P in R

def direct_count(vertices, orientation):
    @cache
    def paths(last, unused):
        if not unused:
            return 1
        return sum(paths(v, unused - {v}) for v in unused if orientation(last, v))

    vertices = frozenset(vertices)
    return sum(paths(v, vertices - {v}) for v in vertices)

def height_table():
    size = 1 << len(free)
    # (end, required forward edges, forbidden forward edges)
    choices = [[] for _ in pairs]
    for i, j in arcs:
        if (i, j) in free:
            bit = 1 << free.index((i, j))
            choices[i].append((j, bit, 0))
            choices[j].append((i, 0, bit))
        else:
            if not points_to(labels[i], labels[j]):
                i, j = j, i
            choices[i].append((j, 0, 0))

    # Each admissible ordered path specifies a face of the 15-dimensional cube.
    faces = Counter()
    def visit(last, used, required, forbidden):
        if used == (1 << len(pairs)) - 1:
            faces[required, forbidden] += 1
            return
        for v, plus, minus in choices[last]:
            if not (used >> v) & 1:
                visit(v, used | (1 << v), required | plus, forbidden | minus)

    for i in range(len(pairs)):
        visit(i, 1 << i, 0, 0)

    table = [0] * size
    for (required, forbidden), n in faces.items():
        excluded = forbidden
        while True:
            table[required | excluded] += n if excluded.bit_count() % 2 == 0 else -n
            if not excluded:
                break
            excluded = (excluded - 1) & forbidden
    # Subset zeta transform evaluates the resulting multilinear polynomial.
    for j in range(len(free)):
        step = 1 << j
        for base in range(0, size, 2 * step):
            for mask in range(base, base + step):
                table[mask + step] += table[mask]
    return table

def check_seed():
    seed = (246, 252, 248, 241, 96, 192, 128, 16)
    def flipped(rows, i, j):
        rows = list(rows)
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
        return tuple(rows)

    def count(rows):
        return direct_count(range(len(rows)), lambda i, j: bool(rows[i] & (1 << j)))

    first = flipped(seed, 2, 3)
    alternate = flipped(seed, 2, 4)
    child = flipped(first, 2, 4)
    assert flipped(alternate, 2, 3) == child
    assert [count(t) for t in (seed, first, alternate, child)] == [25, 15, 53, 27]
    assert all(count(flipped(seed, i, j)) != 27 for i, j in combinations(range(8), 2))

def determinant(a):
    # Fraction-free Bareiss with pivoting, for integer-point polynomial checks.
    a = [row.copy() for row in a]
    n = len(a)
    sign, denom = 1, 1
    for i in range(n-1):
        if a[i][i] == 0:
            j = next((j for j in range(i+1, n) if a[j][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[i][i]
        for j in range(i+1, n):
            for k in range(i+1, n):
                numerator = a[j][k]*pivot - a[j][i]*a[i][k]
                assert numerator % denom == 0
                a[j][k] = numerator // denom
        denom = pivot
    return sign * a[-1][-1]

def main():
    check_seed()
    # Evaluation at eleven distinct integers proves equality in degree at most ten.
    for t in range(11):
        m = [[t if x == y else -int(points_to(x, y)) for y in labels] for x in labels]
        assert determinant(m) == (t*t + t + 3)**4 * (t*t - 4*t - 2)
    assert all(points_to(x, y) != points_to(y, x) for x, y in permutations(range(P), 2))
    assert all(points_to(2*x + e, 2*y + e) == points_to(y, x)
               for x, y in permutations(range(P), 2) for e in (0, 1))
    for x in R:
        star = [i for i, pair in enumerate(pairs) if x in pair]
        assert direct_count(star, lambda i, j: points_to(labels[i], labels[j])) == 5
    table = height_table()
    paley = sum(1 << j for j, (a, b) in enumerate(free) if points_to(labels[a], labels[b]))
    def independent(mask):
        def orientation(i, j):
            edge = (min(i,j), max(i,j))
            if edge in free:
                return bool(mask & (1 << free.index(edge))) == (i < j)
            return points_to(labels[i], labels[j])
        return direct_count(range(len(pairs)), orientation)
    for mask in (0, paley, len(table)-1, table.index(min(table)), table.index(max(table))):
        assert table[mask] == independent(mask)
    spectrum = set(table)
    assert (min(table), max(table), table.count(min(table)), table.count(max(table))) == (9097, 15745, 10, 2)
    assert table[paley] == max(table)
    consecutive = sum(abs(h - table[m ^ (1 << j)]) == 2 for m, h in enumerate(table)
                      for j in range(len(free)) if not (m >> j) & 1)
    dual = sum({2*h - 25, 2*h - 23} <=
               {table[m ^ (1 << j)] for j in range(len(free))} for m, h in enumerate(table))
    print(f"completions={len(table)}, heights={len(spectrum)}, min={min(table)}, max={max(table)}")
    print(f"Paley mask={paley}, H={table[paley]}, single-flip gaps of two={consecutive}")
    print(f"both-child parents in spectrum={sum({2*h-25,2*h-23} <= spectrum for h in spectrum)}, "
          f"both via one free flip each={dual}")
    print(f"min mask={table.index(min(table))}, max mask={table.index(max(table))}")

if __name__ == "__main__":
    main()
