"""Integer certificates for multiscale simplex decompositions of dth powers."""
from itertools import combinations_with_replacement
from math import comb, factorial


def eulerian(d):
    values = [1]
    for size in range(2, d + 1):
        extended = [0, *values, 0]
        values = [(j + 1)*extended[j + 1] + (size-j)*extended[j]
                  for j in range(size)]
    return values


def refinement(d, scale):
    """Row i expresses P_i(scale*n) in the P_j(n) basis."""
    coefficients = [1]
    for _ in range(d + 1):
        new = [0] * (len(coefficients) + scale - 1)
        for k, value in enumerate(coefficients):
            for offset in range(scale):
                new[k + offset] += value
        coefficients = new
    return [[coefficients[k] if 0 <= k < len(coefficients) else 0
             for j in range(d) for k in [scale*(j + 1) - 1 - i]]
            for i in range(d)]


def digits(n, base):
    total = 0
    while n:
        n, digit = divmod(n, base)
        total += digit
    return total


def dyadic_formula(d):
    a = eulerian(d)
    matrix = refinement(d, 2)
    base = 2**d
    packets = {}
    at_scale = a
    scale = 1
    while any(at_scale):
        at_double = [value//base for value in at_scale]
        for j in range(d):
            count = at_scale[j] - sum(q*row[j] for q, row in zip(at_double, matrix))
            assert count >= 0
            if count:
                packets[scale, j] = count
        at_scale = at_double
        scale *= 2
    assert sum(packets.values()) == sum(digits(v, base) for v in a)
    return packets


def test_formula(d, packets):
    for n in range(d + 1):
        assert n**d == sum(v*comb(scale*n + d-1-j, d)
                           for (scale, j), v in packets.items())


# The remaining unit-slope terms are determined uniquely by subtraction.
CERTIFICATES = {
    4: {2: [2]},
    5: {2: [1, 2, 3]},
    6: {2: [1] + [2]*4 + [3]*6},
    7: {2: [1] + [2]*6 + [3]*8 + [4]*6 + [5], 3: [3]},
    8: {2: [2]*9 + [3]*5 + [4]*15, 3: [3]*3 + [4, 5]},
    9: {2: [1] + [2]*6 + [3]*8 + [4]*25 + [5]*8 + [6]*6 + [7],
        3: [3]*6 + [4]*5 + [5]*6},
}


def packing(d, proposed):
    remaining = eulerian(d)
    packets = {}
    for scale, shifts in proposed.items():
        matrix = refinement(d, scale)
        for i in shifts:
            packets[scale, i] = 1 + packets.get((scale, i), 0)
            remaining = [x-y for x, y in zip(remaining, matrix[i])]
    assert min(remaining) >= 0
    packets.update({(1, i): v for i, v in enumerate(remaining) if v})
    test_formula(d, packets)
    return sum(packets.values())


def volume_bound(d):
    """Minimum number of integer dth powers summing to d!."""
    target = factorial(d)
    possible = [r**d for r in range(1, d+1) if r**d <= target]
    cost = [0]
    for n in range(1, target + 1):
        cost.append(1 + min(cost[n-weight] for weight in possible if weight <= n))
    return cost[-1]


def reject_fifty_nine_in_dimension_seven():
    d = 7
    a = eulerian(d)
    triple = refinement(d, 3)
    double = refinement(d, 2)
    for i, j in combinations_with_replacement(range(d), 2):
        left = [x-u-v for x, u, v in zip(a, triple[i], triple[j])]
        if min(left) < 0:
            continue
        for marks in combinations_with_replacement(range(d), 5):
            assert any(sum(double[i][k] for i in marks) > left[k] for k in range(d))


if __name__ == '__main__':
    for d in range(1, 33):
        test_formula(d, dyadic_formula(d))
    for d, cert in CERTIFICATES.items():
        length = packing(d, cert)
        lower = volume_bound(d)
        assert length == lower or (d, lower, length) == (7, 33, 60)
        print(f'd={d}: {length} terms, volume bound {lower}')
    reject_fifty_nine_in_dimension_seven()
    for d in [10, 20, 32, 57]:
        print(f'd={d}: {sum(dyadic_formula(d).values())} dyadic terms')
