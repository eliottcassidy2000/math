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
    # A permutation realizing a path must realize a path within each block of five or two.
    # At most 15 of the 120 orders on five, or one of the two orders on two, can do so.
    blocks, remainder = divmod(n, 5)
    caps[1] = min(caps[1], factorial(n) // (8**blocks * 2**(remainder // 2)))
    return caps


@cache
def onto(width, visits):
    return sum((-1)**(visits - j) * comb(visits, j) * j**width for j in range(1, visits + 1))


def interval_witness(n, distance):
    """Return one feasible relaxed coefficient vector within distance, or exhaust the box."""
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
                return None
            if j == 1:
                count = max(1, lower) | 1
                return (count,) if count <= min(upper, caps[1]) else None
            step = factorial(j - 1)
            first = max(0, -((limit[j - 1] - lower) // (weights[j] * step))) * step
            last = min(caps[j], upper // weights[j])
            for count in range(first, last + 1, step):
                part = count * weights[j]
                tail = search(j - 1, lower - part, upper - part)
                if tail is not None:
                    return tail + (count,)
            return None

        proposal = search(len(weights) - 1, low, high)
        if proposal is not None:
            return width, proposal
    return None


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
