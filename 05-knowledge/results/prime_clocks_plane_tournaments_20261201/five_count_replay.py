"""Continue the five-parent carry sieve using exact child-count constraints.

Input lines have the format 'survivor p a b c d', with first parent 1 implicit.
Other lines may contain the first-stage census. Run with an input path or stdin.
"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, isqrt
from sys import stdin

PAIRS = tuple(combinations(range(4), 2))
OFF_INDEX = {pair: 4 + i for i, pair in enumerate(PAIRS)}


def feature_row(x):
    return [1, *x, *(z*z for z in x), *(x[i]*x[j] for i, j in PAIRS)]


def carry_rows(p, parents):
    for y in range(1, p//2+1):
        point = [(-((g*y + p//2)//p) * pow(g*y, -1, p)) % p for g in parents]
        yield feature_row(point)


def reduced_rows(rows, p):
    basis = {}
    for row in rows:
        v = [x % p for x in row]
        for i in sorted(basis):
            if v[i]:
                multiple = v[i]
                v = [(a-multiple*b) % p for a, b in zip(v, basis[i])]
        pivot = next((i for i, a in enumerate(v) if a), None)
        if pivot is None:
            continue
        inverse = pow(v[pivot], -1, p)
        v = [a*inverse % p for a in v]
        for i, old in basis.items():
            if old[pivot]:
                multiple = old[pivot]
                basis[i] = [(a-multiple*b) % p for a, b in zip(old, v)]
        basis[pivot] = v
    return basis


def projective_quadratics(rows, p):
    # Since affine columns come first, the pivot rows starting at column five
    # are exactly the constraints on a leading form after eliminating affine data.
    pivots = {i-5: row[5:] for i, row in reduced_rows(rows, p).items() if i >= 5}
    free = [i for i in range(10) if i not in pivots]
    for position, first in enumerate(free):
        for tail in product(range(p), repeat=len(free)-position-1):
            q = [0]*10
            q[first] = 1
            for j, value in zip(free[position+1:], tail):
                q[j] = value
            for i, row in pivots.items():
                q[i] = -sum(q[j]*row[j] for j in free) % p
            yield q


def count_form(counts, p):
    return [(d-d*d) % p for d in counts] + [-2*counts[i]*counts[j] % p for i, j in PAIRS]


def recover_counts(q, p):
    def cross(i, j):
        return q[OFF_INDEX[tuple(sorted((i, j)))]]

    moving = []
    for j in range(4):
        i, k = [a for a in range(4) if a != j][:2]
        inverse_count = (cross(i, k)*pow(cross(j, k), -1, p)
                         - 2*q[i]*pow(cross(i, j), -1, p)) % p
        if not inverse_count:
            return None
        moving.append(pow(inverse_count, -1, p))
    expected = count_form(moving, p)
    if any((a*expected[4]-b*q[4]) % p for a, b in zip(q, expected)):
        return None
    first = p + 1 - sum(moving)
    if not 1 <= first < p:
        return None
    return (first, *moving)


def classify(rows, p):
    forms = full = matched = 0
    counts = []
    for q in projective_quadratics(rows, p):
        forms += 1
        if 0 in q[4:]:
            continue
        full += 1
        a, b, c, d, e, f = q[4:]
        if not (a*f % p == b*e % p == c*d % p):
            continue
        matched += 1
        solution = recover_counts(q, p)
        if solution is not None:
            counts.append(solution)
    return forms, full, matched, counts


def positive_control():
    # A translated genuine child-count quadric, so its affine columns matter.
    p = 11
    true = (2, 3, 2, 2, 3)
    coeff = [5, 1, 2, 3, 4, *count_form(true[1:], p)]
    rows = []
    for x in product(range(p), repeat=4):
        row = feature_row(x)
        if sum(a*b for a, b in zip(row, coeff)) % p == 0:
            rows.append(row)
    assert classify(rows, p) == (1, 1, 1, [true])


def verify_whole_census(summaries, totals):
    primes = {p for p in range(73, 318)
              if all(p % d for d in range(2, isqrt(p)+1))}
    if set(summaries) != primes or not set(totals) <= primes:
        raise ValueError("whole replay requires exactly the primes from 73 to 317")
    for p, (orbits, eligible, quadrics, survivors) in summaries.items():
        m = p//2
        expected = (comb(m-1, 4) + (4 if m % 5 == 0 else 0)) // 5
        if orbits != expected or not 0 <= survivors <= quadrics <= eligible <= orbits:
            raise ValueError(f"incorrect orbit census at prime {p}")
        if totals.get(p, {}).get("tuples", 0) != survivors:
            raise ValueError(f"survivor stream disagrees with census at prime {p}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=argparse.FileType("r"), default=stdin)
    parser.add_argument("--whole", action="store_true",
                        help="require the complete first-stage census for 73 <= p <= 317")
    args = parser.parse_args()
    positive_control()
    totals = defaultdict(Counter)
    seen = set()
    summaries = {}
    for line in args.input:
        words = line.split()
        if args.whole and words and words[0] != "survivor":
            if len(words) != 9 or words[1::2] != ["orbits", "height", "quad", "survivors"]:
                raise ValueError(f"invalid first-stage summary: {line.rstrip()}")
            p, *census = map(int, words[::2])
            if p in summaries:
                raise ValueError(f"duplicate summary at prime {p}")
            summaries[p] = census
            continue
        if not words or words[0] != "survivor":
            continue
        if len(words) != 6:
            raise ValueError(f"invalid survivor line: {line.rstrip()}")
        p, *parents = map(int, words[1:])
        if not (1 < parents[0] < parents[1] < parents[2] < parents[3] <= p//2):
            raise ValueError(f"invalid parent representatives: {parents}")
        key = (p, *parents)
        if key in seen:
            raise ValueError(f"duplicate tuple: {key}")
        seen.add(key)
        forms, full, matched, counts = classify(carry_rows(p, parents), p)
        totals[p].update(tuples=1, forms=forms, full_cross=full,
                         matched_products=matched, counts=len(counts))
        for candidate in counts:
            print("remaining-counts", *key, *candidate)
    if args.whole:
        verify_whole_census(summaries, totals)
        print(f"verified {len(summaries)} prime censuses")
    for p in sorted(totals):
        print(p, dict(totals[p]))
    print("total", {key: sum(row[key] for row in totals.values())
                    for key in ("tuples", "forms", "full_cross", "matched_products", "counts")})


if __name__ == "__main__":
    main()
