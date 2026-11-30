"""Small-prime exhaustion, literal gate tests and Hecke ladder certificates."""
from itertools import permutations
from math import isqrt


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def powers_three(q):
    residues = {1}
    residue = 3 % q
    while residue not in residues:
        residues.add(residue)
        residue = 3 * residue % q
    return residues


def candidates(q, sign):
    m = (q - 1) // 2
    if sign == 1:
        for j in range(1, m):
            yield (m + 1, *range(j, m + 1), *range(j))
    else:
        yield tuple(range(m + 2))
        for j in range(1, m + 2):
            yield (*range(j, m + 2), *range(j))


def admissible(path, q, sign, residues):
    for x, y in zip(path, path[1:]):
        if not any((h * y - 2 * x - sign) % q == 0 for h in residues):
            return False
    return True


def gate_arc(x, y):
    return y == x + 1 or y < x - 1


def check_gates():
    rows = []
    for p in range(5, 256):
        if not prime(p):
            continue
        h = powers_three(p)
        m = (p - 1) // 2
        counts = []
        for sign in (1, -1):
            family = set(candidates(p, sign))
            if p <= 11:
                direct = {path for path in permutations(range(m + 2))
                          if all(gate_arc(x, y) for x, y in zip(path, path[1:]))
                          and admissible(path, p, sign, h)}
            survivors = {w for w in family if admissible(w, p, sign, h)}
            if p <= 11:
                assert direct == survivors
            expected = m - 1 if sign == 1 else m + 2
            assert len(survivors) == (expected if len(h) == p - 1 else 0)
            counts.append(len(survivors))
        if p <= 19:
            rows.append((p, len(h), *counts))
    print("prime, order, plus paths, minus paths:", rows)
    orbit = [2_546_212]
    for k in (2, 5, 4, 1):
        numerator = 2 * orbit[-1] + 1
        assert numerator % (3 ** k) == 0
        orbit.append(numerator // 3 ** k)
        assert orbit[-1] % 3
    assert [x % 7 for x in orbit] == [4, 1, 2, 3, 0]
    print("integer trajectory:", orbit)


def height(m):
    return 2 ** m - 1 + 2 * 3 ** (m - 2)


def check_heights():
    for m in range(2, 9):
        flips = {(0, 1), (0, m), (1, m + 1), (m, m + 1)}
        n = m + 2
        dp = [{} for _ in range(1 << n)]
        for x in range(n):
            dp[1 << x][x] = 1
        for mask, ends in enumerate(dp):
            for x, count in ends.items():
                for y in range(n):
                    if mask & (1 << y):
                        continue
                    pair = min(x, y), max(x, y)
                    if (x < y) != (pair in flips):
                        target = dp[mask | (1 << y)]
                        target[y] = target.get(y, 0) + count
        assert sum(dp[-1].values()) == height(m)
    print("ordinary heights m=2..8:", [height(m) for m in range(2, 9)])


def check_ladders():
    limit = 2 + 4 * 5 ** 4
    modulus = 5 ** 5
    coefficients = {}
    for ell in (2, 3):
        vals = { -1: 0, 0: 1}
        for r in range(1, limit):
            vals[r] = ((ell - 4) * vals[r - 1] - ell * vals[r - 2]) % modulus
        coefficients[ell] = vals
    diff = {}
    for m in range(2, limit):
        companion = (coefficients[2][m - 1] +
                     2 * (coefficients[3][m - 2] - coefficients[3][m - 3]))
        diff[m] = (pow(2, m, modulus) - 1 +
                   2 * pow(3, m - 2, modulus) - companion) % modulus
    assert all(d % 5 == 0 for d in diff.values())
    for a in (2, 3, 4):
        print("ordinary mod-25 branch:", a, [diff[a + 4*j] // 5 % 5 for j in range(5)])
    print("delayed mod-125 branch:", [diff[1 + 4*j] // 25 % 5 for j in range(5, 10)])
    for r in range(2, 6):
        ordinary_period = 4 * 5 ** (r - 1)
        delayed_period = ordinary_period // 5
        ordinary = {m % ordinary_period for m in range(2, 2 + ordinary_period)
                    if m % 4 != 1 and diff[m] % 5 ** r == 0}
        delayed = {m % delayed_period for m in range(2, 2 + ordinary_period)
                   if m % 4 == 1 and diff[m] % 5 ** r == 0}
        assert len(ordinary) == 3 and len(delayed) == (1 if r == 2 else 2)
        print("power, ordinary classes/period, delayed classes/period:",
              r, sorted(ordinary), ordinary_period, sorted(delayed), delayed_period)


if __name__ == "__main__":
    check_gates()
    check_heights()
    check_ladders()
