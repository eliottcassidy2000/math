"""Check the odd-prime square charts and ternary pair witnesses."""

from collections import Counter
from math import comb


def chart_centers(prime, power, precision):
    """The center mod p^h only needs its critical input mod p^ceil(h/2)."""
    root_period = prime**power
    rank = 2 * root_period
    modulus = prime**precision
    q = prime ** ((precision + 1) // 2)
    centers = []
    for residue in range(root_period):
        def value(y):
            return comb(root_period * y + residue, rank)

        roots = [y for y in range(q) if (value(y + q) - value(y)) % (q*q) == 0]
        assert len(roots) == 1
        centers.append(value(roots[0]) % modulus)
    return centers


def values(prime, power, precision):
    root_period = prime**power
    rank = 2 * root_period
    modulus = prime**precision
    return Counter(comb(n, rank) % modulus for n in range(root_period * modulus))


def check_square_charts():
    for prime, highest_power, highest_precision in [(3, 2, 5), (5, 1, 4), (7, 1, 3)]:
        for power in range(highest_power + 1):
            for h in range(1, highest_precision + 1):
                modulus = prime**h
                inv_two = pow(2, -1, modulus)
                centers = chart_centers(prime, power, h)
                assert centers == centers[::-1]
                predicted = Counter((center + inv_two * y*y) % modulus
                                    for center in centers for y in range(modulus))
                assert predicted == values(prime, power, h)
    print("whole-period single-slot laws at 3, 5, 7")


def check_ternary_pairs():
    assert [chart_centers(3, a, 4) for a in range(3)] == [
        [10], [64, 70, 64], [64, 1, 10, 16, 7, 16, 10, 1, 64]
    ]
    for h in range(1, 6):
        modulus = 3**h
        single = {rank: set(values(3, a, h)) for a, rank in enumerate([2, 6, 18])}
        for rank in [2, 6, 18]:
            for other_rank in [d for d in single if d >= rank]:
                seen = {(a+b) % modulus for a in single[rank] for b in single[other_rank]}
                missing = set(range(modulus)) - seen
                ranks = rank, other_rank
                if ranks in [(6, 18), (18, 18)] or h == 1:
                    assert not missing
                if ranks == (2, 18) and h >= 2:
                    assert missing == set(range(5, modulus, 9))
                if ranks in [(2, 2), (2, 6)] and h == 2:
                    assert 5 in missing
                if ranks == (6, 6):
                    if h <= 3:
                        assert not missing
                    if h == 4:
                        assert missing == {5, 20, 26, 32, 74, 80}
    print("all six ternary pairs through modulus 243")


if __name__ == "__main__":
    check_square_charts()
    check_ternary_pairs()
