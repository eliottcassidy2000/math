"""Certified intervals missed by all single transitive substitutions in small quotients."""
from functools import cache
from itertools import combinations
from math import comb, factorial, perm

E = (2**61 - 1) * 2**60


@cache
def coefficient_caps(n):
    """Count ordinary permutations consistent with forced in/out slots and paired free slots."""
    ordinary = n - 1
    caps = [0]
    for visits in range(1, (n + 1) // 2 + 1):
        by_degree = [0] * n
        for positions in combinations(range(n), visits):
            gaps = [b - a for a, b in zip(positions, positions[1:])]
            if any(gap < 2 for gap in gaps):
                continue
            runs = [positions[0], *gaps, ordinary - positions[-1]]
            outs = visits - 1 + (runs[-1] > 0)
            ins = visits - 1 + (runs[0] > 0)
            free = ordinary - outs - ins
            swaps = 0
            for j, length in enumerate(runs):
                fixed = (length > 0 and j > 0) + (length > 0 and j < visits)
                swaps += (length - fixed) // 2
            for degree in range(outs, ordinary - ins + 1):
                assignments = perm(degree, outs) * perm(ordinary - degree, ins) * factorial(free)
                by_degree[degree] += assignments // (1 << swaps)
        caps.append(max(by_degree))
    # Reordering each disjoint consecutive block independently bounds the path fraction.
    # At most 45/720, 15/120, and 1/2 of the orders on six, five, and two sites qualify.
    denominator = [1] * (n + 1)
    for k in range(2, n + 1):
        denominator[k] = max([denominator[k-1]] +
                             [factor * denominator[k-size] for size, factor in ((2, 2), (5, 8), (6, 16))
                              if size <= k])
    caps[1] = min(caps[1], factorial(n) // denominator[n])
    return caps


@cache
def onto(width, visits):
    return sum((-1)**(visits - j) * comb(visits, j) * j**width for j in range(1, visits + 1))


def interval_profiles(n, distance):
    """Yield each surviving width with a c1 interval and the higher coefficients."""
    caps = coefficient_caps(n)
    low, high = E - distance, E + distance
    assert caps[1] < low and all(onto(122, j) > high for j in range(2, len(caps)))
    for width in range(1, 122):
        weights = [0] + [onto(width, j) for j in range(1, min(width + 1, len(caps)))]
        limit = [0]
        for j in range(1, len(weights)):
            limit.append(limit[-1] + caps[j] * weights[j])

        def search(j, lower, upper):
            if lower > limit[j] or upper < 0:
                return
            if j == 1:
                count = max(1, lower) | 1
                end = min(upper, caps[1])
                if count <= end:
                    yield (count, end), ()
                return
            step = factorial(j - 1)
            first = max(0, -((limit[j - 1] - lower) // (weights[j] * step))) * step
            last = min(caps[j], upper // weights[j])
            for count in range(first, last + 1, step):
                part = count * weights[j]
                for first_interval, tail in search(j - 1, lower - part, upper - part):
                    yield first_interval, tail + (count,)

        for first_interval, remaining in search(len(weights) - 1, low, high):
            yield width, first_interval, remaining


def interval_witness(n, distance):
    item = next(interval_profiles(n, distance), None)
    if item is None:
        return None
    width, (first, _), remaining = item
    return width, (first,) + remaining


def relaxed_distance(n):
    lower, upper = 0, 1
    while interval_witness(n, upper) is None:
        lower, upper = upper, 2 * upper
    while upper - lower > 1:
        mid = (upper + lower) // 2
        if interval_witness(n, mid) is None:
            lower = mid
        else:
            upper = mid
    return upper, interval_witness(n, upper)


if __name__ == '__main__':
    for size in (9, 10, 11, 12):
        print(size, 'caps', coefficient_caps(size)[1:], flush=True)
        print(size, 'relaxed minimum', relaxed_distance(size), flush=True)

    for size in (9, 10):
        window = list(interval_profiles(size, 2**60 + 1))
        assert all(tail[0] * 2**w == 2**121 and not any(tail[1:]) for w, _, tail in window)
        print(size, 'all wide-window powers', [w for w, _, _ in window])
