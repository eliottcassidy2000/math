"""Test feedback vertex sets of size one and two on the surviving receiver charts.

Usage: python3 apex_receivers.py UNIT_PROFILES RECEIVER_CYCLES_OUTPUT
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb

from packing_filter import TARGET, determinant


@cache
def onto(n, r):
    return sum((-1)**(r-k) * comb(r, k) * k**n for k in range(r + 1))


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def mixed_subsets(m, j):
    return choose(m, j) - choose(m // 2, j) - choose(m - m // 2, j)


def two_apex_caps(n, j):
    m = n - 2
    one_used = 4 * mixed_subsets(m, j)
    both_in_one = 2 * choose(m, j - 1) * (2**(j - 1) - 1)
    both_in_two = 4 * sum(mixed_subsets(m, k) * mixed_subsets(m - k, j - k)
                          for k in range(2, j - 1, 2))
    return one_used, both_in_one, both_in_two


def deletion_degrees(n, j, category):
    """Lower deletion degree from deficit j, upper insertion degree from j-2."""
    m = n - 2
    if category == 0:
        return choose(j - 2, 2), choose(m - j + 2, 2)
    if category == 1:
        return choose(j - 5, 2), 4 * choose(m - j + 3, 2)
    if j < 6:
        return 0, 0
    lower = min(choose(k - 2, 2) + choose(j - k - 2, 2)
                for k in range(2, j - 1, 2))
    return lower, 2 * choose(m - j + 2, 2)


def box_rejection(columns, caps, target):
    if any(sum(v[i] * b for v, b in zip(columns, caps)) < target[i] for i in (0, 1)):
        return "coordinate upper bound"
    # Perpendiculars to the generators include every facet normal of this zonotope.
    for v in [*columns, (0, 1), (1, 0)]:
        widths = [determinant(v, c) * b for c, b in zip(columns, caps)]
        projected = determinant(v, target)
        if not sum(min(0, a) for a in widths) <= projected <= sum(max(0, a) for a in widths):
            return "determinant bound"
    return None


def deletion_separator(n, deficits, columns, normal, target):
    """Certify det(normal, sum_j x_j F(n-j)) <= 0 by summation by parts."""
    if determinant(normal, target) <= 0:
        return False
    for category in range(3):
        scale = Fraction(1)
        prefix = 0
        for j, v in zip(deficits, columns):
            delete, insert = deletion_degrees(n, j, category)
            if delete and insert:
                scale *= Fraction(insert, delete)
            else:
                scale, prefix = Fraction(1), 0
            prefix += scale * determinant(normal, v)
            if prefix > 0:
                return False
    return True


def scenarios(profile_path, candidate_path):
    profiles = {}
    with open(profile_path) as file:
        for line in file:
            row = line.split()
            if row and row[0] == "profile":
                values = list(map(int, row[1:]))
                profiles[tuple(values[:4])] = values[4:10], values[10:16]
    with open(candidate_path) as file:
        for line in file:
            row = line.split()
            if row and row[0] == "open":
                key = tuple(map(int, row[1:5]))
                n, sign = map(int, row[5:7])
                yield key, n, sign, profiles[key]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profiles", help="transcript of unit_receivers.cpp")
    parser.add_argument("candidates", help="transcript of receiver_cycles.py")
    args = parser.parse_args()
    one, two = Counter(), Counter()
    for key, n, sign, rows in scenarios(args.profiles, args.candidates):
        def image(d):
            return tuple(sum(a * onto(d, r) for r, a in enumerate(row, 1)) for row in rows)

        deficits = list(range(2, n, 2))
        columns = [image(n - j) for j in deficits]
        a, b = image(n)
        target = TARGET - sign - a, TARGET + sign - b
        single_caps = [2 * mixed_subsets(n - 1, j) for j in deficits]
        one[box_rejection(columns, single_caps, target) or "open"] += 1
        pair_caps = [two_apex_caps(n, j) for j in deficits]
        rejection = box_rejection(columns, [sum(row) for row in pair_caps], target)
        if not rejection:
            normal = image(1)
            separated = deletion_separator(n, deficits, columns, normal, target)
            rejection = "cycle deletion" if separated else "open"
            print("pair", *key, n, sign, rejection, "normal", normal,
                  "target determinant", determinant(normal, target))
        two[rejection] += 1
    print("One apex:", dict(one))
    print("Two apices:", dict(two))
    assert one == {"coordinate upper bound": 36, "determinant bound": 15}
    assert two == {"coordinate upper bound": 28, "determinant bound": 21, "cycle deletion": 2}


if __name__ == "__main__":
    main()
