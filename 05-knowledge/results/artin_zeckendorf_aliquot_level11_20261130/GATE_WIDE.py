"""Necessary coefficient boxes for a transitive module at the E61 neighbors."""
from itertools import combinations
from math import comb, factorial


PERFECT = (1 << 60) * ((1 << 61) - 1)


def coefficient_box(c, k):
    greatest_base = min(k + 1, c - k + 1)
    low = [0] * (greatest_base + 1)
    high = low.copy()
    labelings = factorial(k) * factorial(c - k)
    for positions in combinations(range(c), k):
        upper = set(positions)
        interior = sum(i in upper and i + 1 not in upper for i in range(c - 1))
        gaps = interior + (0 not in upper) + (c - 1 in upper)
        for j in range(interior + 1):
            term = labelings * comb(interior, j)
            if j % 2:
                low[gaps - j] -= term
            else:
                high[gaps - j] += term
    return low, high


def vectors(low, high, width, target):
    """Enumerate every signed coefficient vector in the box exactly."""
    highest = len(high) - 1
    weight = [j ** width for j in range(highest + 1)]
    lower_sum = [0]
    upper_sum = [0]
    for j in range(1, highest + 1):
        lower_sum.append(lower_sum[-1] + low[j] * weight[j])
        upper_sum.append(upper_sum[-1] + high[j] * weight[j])
    if not lower_sum[-1] <= target <= upper_sum[-1]:
        return

    def extend(base, remainder, coefficients):
        if base == 1:
            if low[1] <= remainder <= high[1]:
                yield tuple(reversed(coefficients + [remainder]))
            return
        smallest = max(low[base], -((upper_sum[base - 1] - remainder) // weight[base]))
        largest = min(high[base], (remainder - lower_sum[base - 1]) // weight[base])
        for value in range(smallest, largest + 1):
            yield from extend(base - 1, remainder - value * weight[base],
                              coefficients + [value])

    yield from extend(highest, target, [])


def main():
    for c, smallest_width in [(8, 54), (9, 53), (10, 51)]:
        cases = set()
        for k in range(c // 2 + 1):
            low, high = coefficient_box(c, k)
            for width in range(1, 129):
                for sign in (-1, 1):
                    for profile in vectors(low, high, width, PERFECT + sign):
                        assert smallest_width <= width <= 60
                        scale = 1 << (60 - width)
                        expected = (sign, -scale, 0, 2 * scale ** 2)
                        assert profile == expected + (0,) * (len(profile) - 4)
                        cases.add((width, sign))
        assert len(cases) == 2 * (61 - smallest_width)
        print("boundary, attainable widths in coefficient box, signs:",
              c, sorted({width for width, sign in cases}), [-1, 1])


if __name__ == "__main__":
    main()
