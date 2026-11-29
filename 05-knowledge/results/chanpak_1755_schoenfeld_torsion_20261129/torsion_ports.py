"""Exact finite examples for TORSION.md. Run with standard Python 3."""

from functools import cache
from math import isqrt, prod


BASE = (894, 508, 504, 944, 224, 448, 392, 769, 16, 374)


def reverse(rows, i, j):
    changed = list(rows)
    changed[i] ^= 1 << j
    changed[j] ^= 1 << i
    return tuple(changed)


def with_apex(rows, mask):
    apex_bit = 1 << len(rows)
    old = tuple(row if mask & (1 << i) else row | apex_bit for i, row in enumerate(rows))
    return old + (mask,)


def path_count(rows):
    @cache
    def tails(vertex, remaining):
        if not remaining:
            return 1
        neighbors = remaining & rows[vertex]
        result = 0
        while neighbors:
            bit = neighbors & -neighbors
            result += tails(bit.bit_length() - 1, remaining ^ bit)
            neighbors ^= bit
        return result

    full = (1 << len(rows)) - 1
    return sum(tails(i, full ^ (1 << i)) for i in range(len(rows)))


def fork_responses():
    forks = (reverse(BASE, 2, 3), reverse(BASE, 2, 7))
    assert path_count(BASE) == 1701 and all(path_count(rows) == 1755 for rows in forks)
    values = {}
    for mask in (0, 8, 128, 136, 16, 256, 272, 385, 387):
        left, right = (path_count(with_apex(rows, mask)) for rows in forks)
        values[mask] = left - right
        print(f'{mask:3}: {left:5} {right:5}')

    def second_difference(i, j):
        a, b = 1 << i, 1 << j
        return values[a | b] - values[a] - values[b] + values[0]

    mixed = (second_difference(3, 7), second_difference(4, 8))
    single = values[387] - values[385]
    assert mixed == (6, -4) and single == 2
    return sum(mixed), single


def prime_list(stop):
    return [p for p in range(3, stop + 1, 2) if all(p % d for d in range(2, isqrt(p) + 1))]


def character(n, p):
    residue = pow(n % p, (p - 1) // 2, p)
    return -1 if residue == p - 1 else residue


def signature(roots, p):
    a, b, c = roots
    cyclic = character(b - a, p) == character(c - b, p) == character(a - c, p)
    out_count = in_count = 0
    for x in range(p):
        signs = [character(x - r, p) for r in roots]
        out_count += signs == [1, 1, 1]
        in_count += signs == [-1, -1, -1]
    return cyclic, out_count, in_count


def eta_coefficients(stop):
    """Coefficients indexed by exponent in q*product(1-q^n)^2(1-q^(11n))^2."""
    poly = [0] * (stop + 1)
    poly[1] = 1
    for exp in range(1, stop):
        for _ in range(4 if exp % 11 == 0 else 2):
            for i in range(stop, exp, -1):
                poly[i] -= poly[i - exp]
    return poly


def level_eleven(primes, mixed, single):
    eta = eta_coefficients(max(primes))
    for p in primes:
        if p == 11:
            continue
        residues = [x**3 - 4*x*x - 160*x - 1264 for x in range(p)]
        roots = [x for x, f in enumerate(residues) if f % p == 0]
        signed_sum = sum(single * character(f, p) for f in residues)
        assert signed_sum == -2 * eta[p]
        if p % 4 != 3 or len(roots) != 3:
            continue
        a, b, c = roots
        sign_moment = sum(mixed * prod(character(x - r, p) for r in (a, b, c)) for x in range(p))
        cyclic, out_count, in_count = signature(roots, p)
        assert sign_moment == signed_sum == -8 * (in_count - out_count)
        assert 4 * (out_count + in_count) == p - (3 if cyclic else 7)
        assert (p + 1 - eta[p]) % 20 == 0
        print(f'p={p:3} roots={roots} a_p={eta[p]:3} A={out_count:2} B={in_count:2}')


def square_class_examples(primes):
    for roots, certs in [((0, 1, 2), {5: 8, 11: 12}), ((0, 1, 3), {5: 4}),
                         ((0, 2, 8), {5: 4}), ((0, 9, 25), {7: 8})]:
        a, b, c = roots
        for p in primes:
            if len({a % p, b % p, c % p}) < 3:
                continue
            order = p + 1 + sum(character((x-a)*(x-b)*(x-c), p) for x in range(p))
            if p in certs:
                assert order == certs[p]
            if p % 4 == 3:
                cyclic, out_count, in_count = signature(roots, p)
                assert cyclic == (order % 8 == 4)
                assert p + 1 - order == 4 * (in_count - out_count)
                assert cyclic == (character((b-a)*(c-a), p) == character((c-b)*(c-a), p) == -1)
                if roots in [(0, 2, 8), (0, 9, 25)]:
                    assert not cyclic


def three_isogeny_certificate(primes):
    for sign in (-1, 1):
        # Both sides have degree four in z, so five test values prove equality.
        for z in range(5):
            left = (z*z - 6*sign*z - 3)**2 - 64*sign*z
            right = (z - sign)**3 * (z - 9*sign)
            assert left == right
    for p in primes:
        if p % 4 != 3 or p in (3, 5):
            continue
        cyclic, _, _ = signature((-20, 7, 12), p)
        assert cyclic == (character(6, p) == character(10, p) == -1)


if __name__ == '__main__':
    primes = prime_list(200)
    mixed_response, single_response = fork_responses()
    level_eleven(primes, mixed_response, single_response)
    square_class_examples(primes)
    three_isogeny_certificate(primes)
