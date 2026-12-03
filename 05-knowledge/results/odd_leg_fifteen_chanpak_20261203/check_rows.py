"""Exact row budgets at the Fermat prime and its septuple."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import isqrt


def octahedral(j):
    return (2 * j**3 + j) // 3


def tetrahedral(j):
    return (j**3 - j) // 6


def representations(total, slots):
    values = []
    while octahedral(len(values)) <= total:
        values.append(octahedral(len(values)))
    inverse = {value: index for index, value in enumerate(values)}

    def visit(start, remaining, budget, rows):
        if remaining == 1:
            last = inverse.get(budget, -1)
            if last >= start:
                yield (*rows, last)
            return
        for i in range(start, len(values)):
            if remaining * values[i] > budget:
                break
            yield from visit(i, remaining - 1, budget - values[i], (*rows, i))

    return visit(0, slots, total, ())


def active_cores(total, slots):
    upper = defaultdict(list)
    for rows in representations(total + 2, slots):
        upper[sum(rows)].append(rows)
    cores = set()
    for old in representations(total, slots):
        for new in upper[sum(old) + 2]:
            first, second = Counter(old), Counter(new)
            cores.add((tuple(sorted((first - second).elements())),
                       tuple(sorted((second - first).elements()))))
    return cores


def check_step(total, old, new):
    assert len(old) == len(new)
    assert sum(map(octahedral, old)) == total
    assert sum(map(octahedral, new)) == total + 2
    assert sum(map(tetrahedral, old)) == sum(map(tetrahedral, new))


def reflected_residuals(total):
    sides = []
    while 144 * (len(sides) + 1)**3 <= total + 1:
        sides.append(len(sides) + 1)
    residuals = []
    for a, b in combinations_with_replacement(sides, 2):
        c = isqrt(a*a + b*b)
        if c*c != a*a + b*b:
            continue
        start = 144 * (a**3 + b**3 + c**3) + 14 * (a + b + c) - 1
        if start <= total:
            residuals.append(total - start)
    return sorted(residuals)


def main():
    prime = 65537
    septuple = 7 * prime
    assert not active_cores(prime, 4) and not active_cores(septuple, 4)
    first = active_cores(prime, 5)
    second = active_cores(septuple, 5)
    assert len(first) == 26 and len(second) == 401 and first.isdisjoint(second)
    check_step(prime, (7, 18, 25, 31, 36), (7, 19, 28, 31, 34))
    check_step(septuple, (21, 37, 47, 55, 71), (21, 37, 47, 64, 64))
    for total, fixed in [(prime, (11, 15, 32, 39)),
                         (septuple, (1, 46, 60, 72))]:
        check_step(total, (5, 11) + fixed, (9, 9) + fixed)
    assert reflected_residuals(prime) == [34266]
    assert reflected_residuals(septuple) == [209592, 427488]
    for residual in (34266, 209592, 427488):
        assert not list(representations(residual, 3))
    for total, fixed in [(prime, (30, 21, 21, 18)),
                         (septuple, (70, 66, 22, 2))]:
        check_step(total, (17, 23, 31) + fixed, (19, 25, 29) + fixed)
    print("Minimum common budget = 5. Common active edit = 6. Reflected right triple = 7.")


if __name__ == "__main__":
    main()
