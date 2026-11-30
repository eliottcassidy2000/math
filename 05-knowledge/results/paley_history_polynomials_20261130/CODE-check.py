"""Check the determinant transfer and the top Golay code on six marked vertices."""
from itertools import combinations
from math import comb


def paley(n):
    squares = {i * i % n for i in range(1, n)}
    return [[int((j - i) % n in squares) for j in range(n)] for i in range(n)]


def char_value(matrix, vertices, x):
    a = [[int(i == j) * x - matrix[i][j] for j in vertices] for i in vertices]
    sign, previous = 1, 1
    for k in range(len(a) - 1):
        if a[k][k] == 0:
            swap = next((j for j in range(k + 1, len(a)) if a[j][k]), None)
            if swap is None:
                return 0
            sign = -sign
            a[k], a[swap] = a[swap], a[k]
        pivot = a[k][k]
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j] = (pivot * a[i][j] - a[i][k] * a[k][j]) // previous
        previous = pivot
    return sign * a[-1][-1] if a else 1


def check_cards(n):
    a = paley(n)
    k, half = n // 4, n // 2
    for size in range(half + 1):
        for selected in combinations(range(n), size):
            complement = sorted(set(range(n)) - set(selected))
            # Both sides are monic of degree n-size; n-size+1 evaluations suffice.
            for x in range(n - size + 1):
                mirror = (-1) ** size * char_value(a, selected, -1-x)
                d = x*x + x + k+1
                rhs = d ** (half-size) * ((x-k)*mirror - (k+1)*char_value(a, selected, x))
                assert rhs == char_value(a, complement, x)


def binary_basis(rows):
    pivots = {}
    for r in rows:
        while r:
            j = r.bit_length() - 1
            if j not in pivots:
                pivots[j] = r
                break
            r ^= pivots[j]
    return list(pivots.values())


def span(rows):
    words = {0}
    for r in rows:
        words |= {r ^ w for w in words}
    return words


def check_golay():
    matrix = paley(23)
    rows = [sum(x << j for j, x in enumerate(row)) for row in matrix]
    extend = lambda r: r | ((r.bit_count() % 2) << 23)
    words = span(binary_basis(extend(r) for r in rows))
    octads = {w for w in words if w.bit_count() == 8}
    assert len(words) == 4096 and len(octads) == 759
    chosen = (1 << 6) - 1
    b = chosen | (1 << 23)
    nearest = [(w, (w & b).bit_count()) for w in octads if (w & b).bit_count() >= 6]
    assert len(nearest) == 1
    altered = rows.copy()
    for i, j in [(0, 1), (2, 3), (4, 5)]:
        altered[i] ^= 1 << j
        altered[j] ^= 1 << i
    code = span(binary_basis(extend(r) for r in altered))
    assert len(code) == 1 << 18
    pairs = {w for w in code if w.bit_count() == 2}
    octad, overlap = nearest[0]
    inside = {1 << i | 1 << j for i, j in combinations(range(24), 2)
              if b >> i & 1 and b >> j & 1}
    if overlap == 7:
        predicted = {1 << i | 1 << j for i, j in combinations(range(24), 2)
                     if octad >> i & 1 and octad >> j & 1}
    else:
        predicted = inside | {octad & ~b}
    assert pairs == predicted
    print(f"Six consecutive vertices: overlap {overlap}, {len(pairs)} weight-two words")
    assert comb(23, 6) == 57 * 7 * 253


if __name__ == "__main__":
    for order in [7, 11]:
        check_cards(order)
        print(f"Complementary-card identity checked on all lower-half subsets at {order}")
    check_golay()
