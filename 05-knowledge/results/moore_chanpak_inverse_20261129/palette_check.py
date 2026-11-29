"""Check all calibrated free slot inventories and their literal tournament witnesses."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, gcd, isqrt, prod


def hamilton_paths(order, mask):
    wins = [[False] * order for _ in range(order)]
    for bit, (i, j) in enumerate(combinations(range(order), 2)):
        if mask & (1 << bit):
            i, j = j, i
        wins[i][j] = True
    return sum(all(wins[i][j] for i, j in zip(path, path[1:]))
               for path in permutations(range(order)))


def bracelet_count(m):
    return sum(6 ** gcd(m, step) - 6 for step in range(m)) // (2 * m)


def literal_bracelets(m):
    seen = set()
    for word in product(range(7), repeat=m):
        if any(word[i-1] == word[i] for i in range(m)):
            continue
        if word == min(w[i:] + w[:i] for w in (word, word[::-1]) for i in range(m)):
            seen.add(word)
    return len(seen)


def main():
    # A single arity above three would exhaust the excess budget of fourteen.
    cases = {sum(7 ** m for m in arities): arities
             for arities in combinations_with_replacement(range(4), 7)
             if sum(2 ** m for m in arities) == 21}
    witnesses = {211: (8, 136648350), 421: (8, 35837514),
                 451: (8, 206431201), 691: (9, 14682435711)}
    assert set(cases) == set(witnesses)
    for target in sorted(cases):
        assert hamilton_paths(*witnesses[target]) == target
        print(cases[target], target, witnesses[target])
    upper = 7 + 14 * Fraction(7 ** 14 - 1, 2 ** 14 - 1)
    assert int(upper) == 579571698
    assert [7 * comb(s + 1, 2) for s in (1, 2, 7)] == [7, 21, 196]
    for m in (3, 5):
        assert bracelet_count(m) == literal_bracelets(m)
    assert 196 + bracelet_count(17) == 77 * 23 * 1301 * 216071 == 497842925041
    assert 196 + bracelet_count(23) == 19961431 * 860061001 == 17168048327252431
    n27 = 196 + bracelet_count(27)
    assert n27 == 3 * 12047 * 5011 * 9337 * 11208773 and n27 > 2 ** 64
    assert all(196 + bracelet_count(m) < 2 ** 32 for m in range(3, 15, 2))
    divisors = (11, 11, 13, 83, 2851633, 5, 3, 49, 11171, 11, 829, 22739,
                131, 13, 49, 1093, 101, 13, 211, 19, 13, 43291)
    for m, d in zip(range(15, 58, 2), divisors, strict=True):
        n = 196 + bracelet_count(m)
        assert n % d == 0 and d not in (1, 7, 21) and n // d not in (1, 7, 21)
    for m, d in ((59, 5951843), (61, 85513), (63, 223)):
        n = 196 + bracelet_count(m)
        assert n % d == 0 and n // d not in (1, 7, 21)
    q = 417628263711911721139531562286671779845528586663
    assert 196 + bracelet_count(65) == 7 * q
    small = [2, 3, 47, 163, 409, 33529, 13451359, 43941361]
    factor = prod(small)
    assert (q - 1) % factor == 0 and factor ** 2 > q and pow(3, q - 1, q) == 1
    for p in small:
        assert all(p % d for d in range(2, isqrt(p) + 1))
        assert gcd(pow(3, (q - 1) // p, q) - 1, q) == 1
    for m in range(3, 200, 2):
        assert bracelet_count(m) % 2 == 1
        if m % 7:
            assert (196 + bracelet_count(m)) % 7 == 0


if __name__ == "__main__":
    main()
