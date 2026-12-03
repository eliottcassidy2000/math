"""Exact finite checks for the odd-leg classifications in MOORE.md."""

from functools import cache
from math import isqrt, prod


def degree(leg):
    return (leg * leg + 3) // 4


def prime_addresses(leg):
    b = (leg * leg - 1) // 2
    return tuple(6 * u + delta for u in (leg, b, b + 1) for delta in (-1, 1))


def check_pell(multiplier, seeds, step, limit):
    generated = set()
    for x, y in seeds:
        while x <= limit:
            assert (x, y) not in generated
            generated.add((x, y))
            x, y = step(x, y)
    direct = set()
    for x in range(1, limit + 1, 2):
        square = 4 * multiplier * degree(x) - 3
        y = isqrt(square)
        if y * y == square:
            direct.add((x, y))
    assert generated == direct
    return len(direct)


def hamilton_paths(rows):
    n = len(rows)
    for i in range(n):
        assert not rows[i] & (1 << i)
        for j in range(i):
            assert bool(rows[i] & (1 << j)) != bool(rows[j] & (1 << i))

    @cache
    def paths(v, unused):
        if not unused:
            return 1
        return sum(paths(j, unused ^ (1 << j)) for j in range(n)
                   if (rows[v] & unused) & (1 << j))

    full = (1 << n) - 1
    return sum(paths(v, full ^ (1 << v)) for v in range(n))


def check_integral_curves():
    # Published integral abscissas, with the linear change of variable and minimum model.
    rows = [
        ((1, 3, 7), 84, 31, (0, -804, -7040),
         [-22, -18, -10, 32, 53, 140], [1]),
        ((1, 3, 21), 28, 10, (1, -105, -297),
         [-9, -7, -3, 11, 18, 51], [1]),
        ((1, 7, 21), 588, 175, (0, -53508, -4587968),
         [-154, -139, -126, -118, -112, 266, 336, 413, 476, 1022, 1346, 2534,
          7469, 59136], [1, 13]),
        ((3, 7, 21), 196, 26, (1, -457, -2185), [-19, -5, 23, 31, 170], [1]),
    ]
    for multipliers, slope, offset, (a2, a4, a6), abscissas, expected in rows:
        def cubic(u):
            return u**3 + a2*u*u + a4*u + a6

        assert all(isqrt(cubic(u))**2 == cubic(u) for u in abscissas)
        heights = [(u + offset) // slope for u in abscissas
                   if (u + offset) % slope == 0 and u + offset >= slope]
        assert heights == expected
        for h in heights:
            assert all(isqrt(4*i*h-3)**2 == 4*i*h-3 for i in multipliers)
        # Equality at four arguments establishes the cubic change-of-variable identity.
        k = prod(multipliers)
        y_scale = 27 if a2 == 1 else 1
        for h in range(4):
            square = prod(4*i*h - 3 for i in multipliers)
            assert y_scale**2 * cubic(slope*h-offset) == k*k*square


def check_supports():
    corners = [1, 3, 7, 21]
    units = {3: (2, 1), 7: (8, 3), 21: (55, 12), 63: (8, 1), 147: (97, 8)}
    for pos, i in enumerate(corners):
        for j in corners[pos+1:]:
            x, y = isqrt(4*i-3), isqrt(4*j-3)
            a, b = units[i*j]
            assert a*a - i*j*b*b == 1
            for _ in range(8):
                x, y = a*x+i*b*y, j*b*x+a*y
                h, rem = divmod(x*x+3, 4*i)
                assert rem == 0 and h % 2 == 1 and y*y == 4*j*h-3
                if h > 13:
                    assert [m for m in corners if isqrt(4*m*h-3)**2 == 4*m*h-3] == [i, j]
    squares = {r*r % 19 for r in range(19)}
    for i, (h, r) in zip(corners, [(2, 9), (4, 8), (14, 3), (6, 8)]):
        assert [j for j in corners if (4*j*h-3) % 19 in squares] == [i]
        assert (r*r-4*i*h+3) % 19 == 0
    assert all((4*j*9 - 3) % 19 not in squares for j in corners)


def main():
    limit = 100_001
    triples = check_pell(3, [(1, 3)], lambda x, y: (2*x + y, 3*x + 2*y), limit)
    sevens = check_pell(7, [(1, 5), (3, 9), (7, 19)],
                        lambda x, y: (8*x + 3*y, 21*x + 8*y), limit)
    check_integral_curves()
    check_supports()
    for prime, survivors in [(5, {0}), (7, {0, 3, 4})]:
        # One odd lift of each class allows the address formula to divide by 2.
        assert {t % prime for t in range(1, 2*prime, 2)
                if all(value % prime for value in prime_addresses(t))} == survivors
    assert prime_addresses(15) == (89, 91, 671, 673, 677, 679)
    assert [degree(t) for t in (1, 3, 5, 9, 15)] == [1, 3, 7, 21, 57]
    triangle = (2, 4, 1)
    six_sites = (22, 60, 56, 49, 32, 1)
    high_sites = ((1 << 6) - 1) << 3
    nine_sites = tuple(mask | high_sites for mask in triangle) + tuple(
        mask << 3 for mask in six_sites
    )
    counts = tuple(hamilton_paths(rows) for rows in (triangle, six_sites, nine_sites))
    assert counts == (3, 19, 57)
    print(f'Lower legs through {limit}: {triples} tripling and {sevens} septupling pairs.')
    print('All three-corner starts: 1, 13. Unique four-corner start: 1.')
    print('Modular sieve passed. Hamilton counts:', counts)


if __name__ == '__main__':
    main()
