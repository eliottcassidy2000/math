"""Check the previous four-block model against the conductor-five ray character."""
from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb
from pathlib import Path
import sys

from flint import arb, ctx, fmpz_poly

RESULTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RESULTS / "prime_transport_fifth_repair_20261203"))
sys.path.insert(0, str(RESULTS / "golden_quintic_recursive_colors_20261203"))

from abc_crossings import check, class_key, fib_test, primes_through, word_prefix
from hecke_color import ray
from holtz_sampling_check import fib_pair
from synthetic_cells import moment_direction, round_count


def first_cell():
    a, b = 12**5, 13**5
    primes = primes_through(b)
    start = bisect_left(primes, a)
    locations = primes[start:]
    word = word_prefix(b + 5)
    records = defaultdict(list)
    for p in locations:
        records[class_key(p, 5, word)].append(p)
    leaf = max(records.values(), key=len)
    size = len(leaf) // 4
    groups = [leaf[g*size:(g+1)*size] for g in range(4)]
    active = {p for group in groups for p in group}
    others = [p for p in locations if p not in active]
    v = moment_direction(groups, {p: arb(p).log() for p in active})
    phase = Fraction(1, 2) + Fraction(start, 5)
    count = int(phase)
    total = arb(phase.numerator) / phase.denominator
    result = {}
    for i, p in enumerate(others + sorted(active)):
        baseline = int(phase + Fraction(i+1, 5)) - int(phase + Fraction(i, 5))
        weight = 0 if i < len(others) else v[(i-len(others)) // size]
        total += (1 + arb(weight)) / 5
        next_count = round_count(total)
        result[p] = (baseline, next_count-count, int(fib_test(p)), p in active)
        count = next_count
    for model in (0, 1):
        hist = Counter(class_key(p, 5, word) for p in locations if result[p][model])
        if model == 0:
            baseline_hist = hist
        else:
            check(hist == baseline_hist, "endpoint histograms")
    mismatches = tuple(sum(row[i] != row[2] for row in result.values()) for i in (0,1))
    check((len(locations), mismatches) == (2421, (792,784)), "full cell comparison")
    print("Eligible primes, reference mismatches, four-block mismatches:", len(locations), *mismatches)
    return result


def check_generators(results):
    # Coefficients in ascending powers of zeta. Each norm is prime.
    controls = [
        (248891, (2,0,12,-17), 4, 154050, (1,1,0,False)),
        (248981, (5,4,24,0), 0, 0, (0,0,1,False)),
        (250031, (8,-1,10,-16), 4, 84729, (0,1,0,True)),
    ]
    cyclotomic = fmpz_poly([1,1,1,1,1])
    for p, coeff, color, fibonacci, expected in controls:
        norm = cyclotomic.resultant(fmpz_poly(list(coeff)))
        jet = tuple(sum(c*comb(i,k) for i,c in enumerate(coeff) if i >= k) % 5
                    for k in range(4))
        check(norm == p and ray(jet) == color, "principal prime and ray class")
        check(fib_pair((p-1)//5, p)[0] == fibonacci, "Fibonacci residue")
        check(results[p] == expected and (color == 0) == bool(expected[2]), "local test")
        print("p, generator jet, ray exponent, Fibonacci residue, reference/modified/actual/active:",
              p, jet, color, fibonacci, results[p])


if __name__ == "__main__":
    ctx.prec = 260
    check_generators(first_cell())
