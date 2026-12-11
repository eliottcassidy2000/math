"""Compare the dyadic simplex and polygonal formulas with complete periods."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod


def valuation(n):
    assert n > 0
    return (n & -n).bit_length() - 1


def profile(rank):
    """Map an output ideal exponent to its fraction of the input measure."""
    weights = Counter()
    for j in range(rank):
        depth = max(j, rank - 1 - j).bit_length()
        exponent = depth - valuation(rank * comb(rank - 1, j))
        assert exponent >= 0
        weights[exponent] += Fraction(1, 2**depth)
    assert sum(weights.values()) == 1
    return weights


def residues(weights, precision):
    modulus = 2**precision
    mass = [Fraction(0)] * modulus
    for exponent, weight in weights.items():
        step = 2 ** min(precision, exponent)
        for target in range(0, modulus, step):
            mass[target] += weight * Fraction(step, modulus)
    return mass


def simplex(rank, n):
    return comb(n + rank - 1, rank)


def histogram(rank, precision):
    modulus = 2**precision
    period = modulus << (rank.bit_length() - 1)
    counts = Counter(simplex(rank, n) % modulus for n in range(period))
    return [Fraction(counts[target], period) for target in range(modulus)]


def sum_profile(ranks):
    weights = Counter()
    choices = [profile(rank).items() for rank in ranks]
    for terms in product(*choices):
        weights[min(exponent for exponent, weight in terms)] += prod(
            weight for exponent, weight in terms
        )
    return weights


def cyclic_convolution(left, right):
    modulus = len(left)
    return [sum(left[x] * right[(t - x) % modulus] for x in range(modulus))
            for t in range(modulus)]


def check_simplex_counts():
    ranks = list(range(1, 41)) + [55, 56, 61, 85, 127]
    for rank in ranks:
        weights = profile(rank)
        assert weights == profile(2 * rank)
        reverse = int(f"{rank:b}"[::-1], 2)
        assert weights == profile(reverse)
        for h in range(1, 8):
            assert histogram(rank, h) == residues(weights, h), (rank, h)
    for h in range(1, 6):
        for ranks_to_sum in [(3, 6, 18, 36), (2, 3, 6), (3,) * 5, (18, 36)]:
            distribution = histogram(ranks_to_sum[0], h)
            for rank in ranks_to_sum[1:]:
                distribution = cyclic_convolution(distribution, histogram(rank, h))
            assert distribution == residues(sum_profile(ranks_to_sum), h)
    print(f"{len(ranks)} ranks, precisions 1–7; four convolutions, precisions 1–5")


def check_tied_clock():
    for h in [1, 2]:
        modulus = 2**h
        period = modulus * 32
        tied = Counter((simplex(18, n) + simplex(36, n)) % modulus for n in range(period))
        common = [Fraction(tied[t], period) for t in range(modulus)]
        independent = residues(sum_profile((18, 36)), h)
        if h == 1:
            assert common == independent == [Fraction(5, 8), Fraction(3, 8)]
        else:
            assert common == [Fraction(n, 32) for n in [13, 6, 7, 6]]
            assert independent == [Fraction(n, 32) for n in [11, 6, 9, 6]]
    print("tied and independent ranks 18, 36 first differ modulo 4")


def check_platonic_counts():
    for h in range(2, 7):
        modulus = 2**h
        period = 2 * modulus
        functions = [
            lambda n: comb(n + 2, 3),
            lambda n: n * (5 * n * n - 5 * n + 2) // 2,
            lambda n: n * (9 * n * n - 9 * n + 2) // 2,
            lambda n: n * (2 * n * n + 1) // 3,
            lambda n: n**3,
        ]
        shapes = []
        for f in functions:
            counts = Counter(f(n) % modulus for n in range(period))
            shapes.append([Fraction(counts[t], period) for t in range(modulus)])
        tetrahedral, icosahedral, dodecahedral, octahedral, cubes = shapes
        assert tetrahedral == icosahedral == dodecahedral
        assert set(octahedral) == {Fraction(1, modulus)}
        for smooth_count in [1, 2, 3]:
            law = residues(sum_profile((3,) * smooth_count), h)
            for cube_count in [1, 2, 3]:
                law = cyclic_convolution(law, cubes)
                total = smooth_count + cube_count
                expected = [(1 + Fraction([1, 0, -1, 0][r % 4], 2**(total - 1)))
                            / modulus for r in range(modulus)]
                assert law == expected

        if h < 3:
            continue
        law = [Fraction(1)] + [Fraction(0)] * (modulus - 1)
        scaled = law.copy()
        scaled_cube_counts = Counter((8 * n**3) % modulus for n in range(modulus))
        scaled_cube = [Fraction(scaled_cube_counts[r], modulus) for r in range(modulus)]
        for count in range(1, 5):
            law = cyclic_convolution(law, cubes)
            scaled = cyclic_convolution(scaled, scaled_cube)
            all_even = Fraction(1, 2**count)
            expected = [(1 if r % 2 else 1 - 2 * all_even) / Fraction(modulus)
                        + all_even * scaled[r] for r in range(modulus)]
            assert law == expected
    print("five Platonic shapes, nine mixed budgets and the pure-cube recursion")


def check_polygonal_counts():
    for sides in range(3, 25):
        for precision in range(1, 8):
            modulus = 2**precision
            counts = Counter(
                (n + (sides - 2) * comb(n, 2)) % modulus for n in range(2 * modulus)
            )
            if sides % 4:
                assert len(counts) == modulus and set(counts.values()) == {2}
                continue
            terms = set(counts)
            sums = {0}
            for budget in range(1, 5):
                sums = {(x + y) % modulus for x in sums for y in terms}
                if budget == 3 and precision >= 3:
                    assert len(sums) < modulus
            assert len(sums) == modulus
    print("polygonal sides 3–24, precisions 1–7, budgets through 4")


if __name__ == "__main__":
    check_simplex_counts()
    check_tied_clock()
    check_platonic_counts()
    check_polygonal_counts()
