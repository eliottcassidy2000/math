"""Test the module profiles and finite-sieve assertions by independent methods."""
from itertools import permutations
from math import gcd, lcm
from density import generated_support
from ribbon import check, h_and_q2, is_prime_by_trial

MODULES = [
    ((6, 12, 8, 1), (5, 32)),
    ((14, 28, 56, 48, 33, 3), (41, 416)),
    ((156, 109, 184, 128, 106, 201, 141, 18), (313, 5224)),
]


def permutation_profile(rows):
    """One permutation and a cut count a two-slot cover, including empty slots."""
    size = len(rows)
    singles = covers = 0
    for i in range(size):
        check((rows[i] >> i) & 1, 0, "loop")
        for j in range(i + 1, size):
            check(((rows[i] >> j) & 1) + ((rows[j] >> i) & 1), 1, "pair")
    for path in permutations(range(size)):
        broken = sum(not (rows[a] & (1 << b)) for a, b in zip(path, path[1:]))
        if broken == 0:
            singles += 1
            covers += size + 1
        elif broken == 1:
            covers += 1
    return singles, covers


def check_composite_pairs(limit=150_000):
    """Test the single-seven correction when new counts have prime-square factors."""
    generators = {3, 5, 35, 49, 63, 343, 121, 169, 7*121, 7*169}
    generated = generated_support(generators, limit)
    for n in range(1, limit + 1):
        remainder = n
        powers = {}
        for p in (3, 5, 7, 11, 13):
            powers[p] = 0
            while remainder % p == 0:
                remainder //= p
                powers[p] += 1
        has_pair = powers[11] >= 2 or powers[13] >= 2
        seven_ok = powers[7] != 1 or powers[3] >= 2 or powers[5] >= 1 or has_pair
        expected = remainder == 1 and powers[11] % 2 == powers[13] % 2 == 0 and seven_ok
        check(generated[n], int(expected), f"composite pair membership at {n}")
    check(generated[7*121*169], 1, "two sevenfold representations")
    check(generated[7*11*13], 0, "partial composite generators")


def main():
    u = v = 1
    for rows, profile in MODULES:
        check(permutation_profile(rows), profile, "permutation profile")
        check(h_and_q2(rows), profile, "subset profile")
        u *= profile[0]
        v *= profile[1]
    a, b = 25899, 38266
    check((u, v), (64165, 69541888), "ordinal seed")
    check((a + b, gcd(a*u, b*v)), (u, 1), "sieve criterion")
    small_rows = (26, 44, 57, 48, 34, 1)
    check(permutation_profile(small_rows), (31, 328), "second reader seed")
    dyadic_rows = (28, 53, 56, 50, 32, 1)
    check(permutation_profile(dyadic_rows), (23, 272), "binary residue seed")
    for d in range(1, 13):
        modulus = 1 << d
        residues = {a * pow(5, k, modulus) * 23**j % modulus
                    for k in range(1 << max(0, d - 2)) for j in (0, 1)}
        check(residues, set(range(1, modulus, 2)), f"all units modulo 2^{d}")
    check_composite_pairs()
    primes = [p for p in range(2, 1001) if is_prime_by_trial(p)]
    exponent = 2
    for p in primes:
        exponent = lcm(exponent, p - 1)
    for p in primes:
        residue = (a * pow(u, exponent, p) + b * pow(v, exponent, p)) % p
        check(gcd(residue, p), 1, f"finite sieve at {p}")
    check((a*pow(u, exponent, 8) + b*pow(v, exponent, 8)) % 8, 3, "lower residue")
    check((a*u + b*v) % (17*17), 0, "composite control")
    check((u*pow(v, -1, 47) % 47, -b*pow(a, -1, 47) % 47), (16, 43), "47 obstruction")
    check(pow(43, 23, 47), 46, "nonsquare")
    print("The composite-pair membership rule agrees on every height through 150000.")
    print("Verified five module profiles, all odd residues through modulus 4096, and all 168 sieve primes through 1000.")


if __name__ == "__main__":
    main()
