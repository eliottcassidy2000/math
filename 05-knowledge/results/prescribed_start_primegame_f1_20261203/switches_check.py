"""Exact arithmetic for the two absolute-score constructions in SWITCHES.md."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb
import subprocess
import sys


def theta(degree):
    return comb(degree + 2, 3)


def reservoir_degrees(base):
    """Compute the degrees of the published shared-reservoir board at state zero."""
    parameters = [(1, 1, 1), (base, 1, 1), (base, base, 1), (base, base, base)]
    groups = 4 * (base - 1)
    calibrators = 2 * base + 3
    wins = []
    calibrator_thresholds = []
    for kind, (s, r, t) in enumerate(parameters):
        for copy in range(base - 1):
            shift = 4 * (groups - 1 - (kind * (base - 1) + copy))
            wins.extend(shift + degree for degree in (3, 3 + r + t, 3 + r + s, 3 + t + s))
        calibrator_thresholds.extend([0, 1 + r + t, 2 + r, 3 + t])
    for j in range(base):
        extra = 0 if j == 0 else 2 * (base - 1)
        wins.append(2 * groups + extra + base - 1 - j + calibrators)
    for j in range(calibrators):
        beaten = sum(w <= j for w in calibrator_thresholds) * (base - 1)
        wins.append(beaten + calibrators - 1 - j)
    assert len(wins) == 19 * base - 13
    assert sum(wins) == comb(len(wins), 2)
    return wins


def forward_coefficients(values):
    result = []
    while values:
        result.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    return result


def newton(coefficients, x):
    return sum(c * comb(x, j) for j, c in enumerate(coefficients) if j <= x)


def small_cores():
    counts = Counter()
    total = 0
    for n in range(3, 9):
        command = ["gentourng", "-cq", str(n)]
        for encoding in subprocess.check_output(command).splitlines():
            total += 1
            entering = [0] * n
            for (x, y), bit in zip(combinations(range(n), 2), encoding):
                if bit == ord("1"):
                    entering[y] |= 1 << x
                else:
                    entering[x] |= 1 << y

            @lru_cache(None)
            def paths_to(mask, end):
                other = mask ^ (1 << end)
                if not other:
                    return 1
                possible = other & entering[end]
                count = 0
                while possible:
                    bit = possible & -possible
                    count += paths_to(other, bit.bit_length() - 1)
                    possible ^= bit
                return count

            h = sum(paths_to((1 << n) - 1, v) for v in range(n))
            if h in (5, 35, 63):
                ds = [n - 1 - row.bit_count() for row in entering]
                c = comb(n, 3) - sum(comb(d, 2) for d in ds)
                deficit = comb(n + 2, 4) - sum(map(theta, ds))
                counts[h, n, c, deficit] += 1
            paths_to.cache_clear()
    assert total == 6404
    assert counts == Counter({
        (5, 4, 2, 5): 1,
        (35, 7, 6, 23): 1,
        (35, 7, 6, 25): 1,
        (63, 8, 8, 34): 1,
        (63, 8, 8, 38): 1,
    })
    print("strong core classes", total, sorted(counts.items()))


def suffix_conductor(degrees, start_m):
    """A polynomial overlap certificate plus the entire uncovered finite prefix."""
    def minimum(m):
        return sum(theta(d + m) for d in degrees)

    def overlap(m):
        return comb(m + 2, 4) - 1117 - (minimum(m + 1) - minimum(m))

    certificate = forward_coefficients([overlap(start_m + i) for i in range(5)])
    assert min(certificate) >= 0
    guaranteed = minimum(start_m) + 559
    mask = (1 << guaranteed) - 1
    reached, subset_sums, m = 0, 1, 0
    while minimum(m) < guaranteed:
        reached |= (subset_sums << minimum(m)) & mask
        subset_sums |= subset_sums << theta(m)
        m += 1
    return (mask ^ reached).bit_length(), guaranteed, certificate


def main():
    degrees = reservoir_degrees(4)
    size = len(degrees)
    score = sum(map(theta, degrees))
    assert size == 63 and score == 496395
    assert comb(size, 3) - sum(comb(d, 2) for d in degrees) == 5472

    # A transitive suffix has one site of each degree 0,...,m-1.
    m = 15
    sums = 1
    for d in range(m):
        sums |= sums << theta(d)
    total = comb(m + 2, 4)
    assert sums.bit_length() == total + 1 and total == 2380
    assert (sums >> 559) & ((1 << (total - 1117)) - 1) == (1 << (total - 1117)) - 1
    assert (sums >> 558) & 1 == 0
    upper_minus_step = lambda m: comb(m + 2, 4) - 1117 - theta(m)
    assert min(forward_coefficients([upper_minus_step(m + i) for i in range(5)])) >= 0

    for ds, m, expected in [([4, 6, 6, 6], 15, 6319), (degrees, 47, 5561674)]:
        conductor, bound, cert = suffix_conductor(ds, m)
        assert conductor == expected
        print("transitive suffix", m, conductor, bound, cert)

    def raw_baseline(b):
        return score + sum(theta(size + d) for d in reservoir_degrees(b))

    coefficients = forward_coefficients([raw_baseline(b) for b in range(4, 9)])
    baseline = lambda b: newton(coefficients, b - 4)
    assert all(baseline(b) == raw_baseline(b) for b in range(4, 51))
    overlap = lambda b: b**4 - (baseline(b + 1) - baseline(b))
    # Bisection finds a candidate. Positivity on the entire tail is then certified.
    lo, hi = 4, 5
    while overlap(hi) < 0:
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if overlap(mid) < 0:
            lo = mid
        else:
            hi = mid
    certificate = forward_coefficients([overlap(hi + i) for i in range(5)])
    assert overlap(hi - 1) < 0 and min(certificate) >= 0 and min(coefficients) >= 0
    print("all-vertex bank polynomial", coefficients)
    print("all-vertex bank", hi, baseline(hi), certificate)


if __name__ == "__main__":
    main()
    if "--cores" in sys.argv:
        small_cores()
