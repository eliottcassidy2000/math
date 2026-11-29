"""Replay the arithmetic atom identities and two elliptic coefficient tests."""

from math import gcd, isqrt


def prime_table(limit):
    flags = bytearray([1]) * (limit + 1)
    flags[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            for multiple in range(p * p, limit + 1, p):
                flags[multiple] = 0
    return flags


def atom_table(limit):
    flags = bytearray(n > 1 and n % 2 == 1 and n not in (7, 21)
                      for n in range(limit + 1))
    for left in range(3, isqrt(limit) + 1, 2):
        if left in (7, 21):
            continue
        for right in range(left, limit // left + 1, 2):
            if right not in (7, 21):
                flags[left * right] = 0
    return flags


def character_11(n):
    value = pow(n, 5, 11)
    return -1 if value == 10 else value


def check_counts(limit, primes):
    atoms = atom_table(limit)
    prime_counts = [0] * 11
    small_prime_counts = [0] * 11
    atom_counts = [0] * 11
    correction = [0] * 11
    for residue, sign in ((8, 1), (7, -1), (3, -1), (10, -1)):
        correction[residue] += sign
    for n in range(2, limit + 1):
        prime_counts[n % 11] += primes[n]
        atom_counts[n % 11] += atoms[n]
        if n % 7 == 0:
            p = n // 7
            small_prime_counts[p % 11] += primes[p]
        if n >= 343:
            assert sum(atom_counts) == sum(prime_counts) + sum(small_prime_counts) - 2
            for a in range(1, 11):
                assert atom_counts[a] == prime_counts[a] + small_prime_counts[8*a % 11] + correction[a]
    return sum(atom_counts)


def trace(p, linear, constant):
    """Trace on y^2+y=x^3-x^2+linear*x+constant, for odd p."""
    squares = {y * y % p for y in range(1, p)}
    total = 0
    for x in range(p):
        discriminant = (1 + 4 * (x**3 - x*x + linear*x + constant)) % p
        if discriminant:
            total += 1 if discriminant in squares else -1
    return -total


def check_traces(primes, bound=1000):
    ambiguous = {
        r for r in range(55)
        if gcd(r, 55) == 1 and r % 5 == 1 and character_11(r) == -1
    }
    assert ambiguous == {6, 21, 41, 46, 51}
    a7, b7 = trace(7, -10, -20), trace(7, -7, 10)
    assert (a7, b7) == (-2, 0)
    witnesses = {}
    prime_count = 0
    for p in range(3, bound + 1):
        if not primes[p] or p in (5, 7, 11):
            continue
        prime_count += 1
        a, b = trace(p, -10, -20), trace(p, -7, 10)
        assert (a - p - 1) % 5 == 0
        assert (b == 0) == (character_11(p) == -1)
        candidates = [(p, a, b, True)]
        if p >= 5:
            candidates.append((7*p, a7*a, b7*b, False))
        for n, a_n, b_n, is_prime in candidates:
            signature = (n % 55, a_n % 5, int(b_n == 0))
            if n in (61, 721):
                witnesses[n] = signature
            if n % 5 != 1:
                assert ((a_n - n - 1) % 5 == 0) == is_prime
            elif character_11(n) == 1:
                assert (b_n != 0) == is_prime
            else:
                assert n % 55 in ambiguous and signature[1:] == (2, 1)
    assert witnesses == {61: (6, 2, 1), 721: (6, 2, 1)}
    return prime_count


def good_coefficient(factors, linear, constant):
    value = 1
    for p, e in factors:
        a_p = trace(p, linear, constant)
        previous, current = 1, a_p
        for _ in range(1, e):
            previous, current = current, a_p * current - p * previous
        value *= current
    return value


def check_forks():
    fork_heights = [
        ([(5, 2)], (-4, 4)),
        ([(23, 1)], (-1, -9)),
        ([(3, 5), (7, 1)], (32, 0)),
        ([(3, 3), (5, 1), (13, 1)], (20, 0)),
    ]
    for factors, expected in fork_heights:
        assert (good_coefficient(factors, -10, -20),
                good_coefficient(factors, -7, 10)) == expected


def check_perfect_center():
    mersenne = 2**61 - 1
    center = 2**60 * mersenne
    small, large = 2_432_582_681, 1_092_853_292_237_112_554_142_488_617
    assert small * large == center + 1  # primality certificates in UPPER-PRIME-PROFILES.md
    assert (center - 1) % 27 == 0 and (center - 1) % 81 != 0
    assert sum(3**i for i in range(4)) % 5 == 0
    assert (2 * center) % 5 == 2 and (small + 1) * (large + 1) % 5 == 1
    assert center % 11 == 1 and character_11(center + 1) == -1
    prime_trace = 2_829_136_165
    assert 4 * mersenne == prime_trace**2 + 11 * 332_942_883**2
    assert prime_trace * 2**30 == 3_037_761_826_151_464_960


if __name__ == "__main__":
    limit = 100_000
    primes = prime_table(limit)
    print(f"All residue counts verified, 343 <= x <= {limit}. A({limit}) = {check_counts(limit, primes)}")
    print(f"Both elliptic traces verified at 7 and {check_traces(primes)} eligible primes through 1000.")
    print("Both coefficient signatures at 61 and 721 equal (6, 2, 1).")
    check_forks()
    check_perfect_center()
    print("Perfect-center coefficient table verified.")
