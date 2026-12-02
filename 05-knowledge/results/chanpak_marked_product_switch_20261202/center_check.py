"""Exact single-arc seed reads and residue generators for the shared midpoint."""
from itertools import combinations
from math import gcd

SEEDS = [
    ((10,40,19,196,139,29,55,103), (3,4), (383,389,5960)),
    ((2,32,27,83,163,141,55,79), (4,5), (191,209,3656)),
    ((6,68,136,131,15,31,61,115), (0,3), (313,307,5008)),
    ((260,189,240,197,361,265,163,49,206), (3,8), (1991,2003,33172)),
]
VALUATION_SEEDS = [
    ((2,32,19,23,163,77,31,111), (4,5), (143,155,2888)),
    ((2,40,35,133,15,89,31,119), (2,3), (199,217,3760)),
]
FRONT = (8,129,67,38,15,23,59,125)


def reads(rows):
    n = len(rows)
    full = (1 << n) - 1
    for i, j in combinations(range(n), 2):
        assert bool(rows[i] & 1 << j) != bool(rows[j] & 1 << i)
    assert all((row & (1 << i)) == 0 and row <= full for i, row in enumerate(rows))
    starts = [[0] * n for _ in range(full+1)]
    height = [0] * (full+1)
    height[0] = 1
    for subset in range(1,full+1):
        for i in range(n):
            if not subset & 1 << i:
                continue
            rest = subset ^ (1 << i)
            starts[subset][i] = (sum(starts[rest][j] for j in range(n)
                                      if rows[i] & rest & 1 << j) if rest else 1)
        height[subset] = sum(starts[subset])
    two_slot = sum(h*height[full ^ subset] for subset,h in enumerate(height))
    return height[full], two_slot


def flip(rows, pair):
    i,j = pair
    updated = list(rows)
    updated[i] ^= 1 << j
    updated[j] ^= 1 << i
    return updated


def group_growth(h, ratio, modulus):
    orbit = set(h)
    power = ratio
    while power not in h:
        orbit.update(x*power % modulus for x in h)
        power = power*ratio % modulus
    return orbit


def quotient_coefficients(rows, mark):
    """Count compressed Hamilton words by visits to the marked module."""
    ordinary = set(range(len(rows))) - {mark}
    counts = [0] * (len(rows)+1)

    def extend(last, unused, visits):
        if not unused and visits:
            counts[visits] += 1
        for vertex in tuple(unused) + (mark,):
            if last is not None and not (rows[last] & (1 << vertex)):
                continue
            extend(vertex, unused - {vertex}, visits + (vertex == mark))

    extend(None, ordinary, 0)
    return counts


def check_residue_image():
    modulus = 2520  # 8 * 9 * 5 * 7
    units = {v for v in range(modulus) if gcd(v, modulus) == 1}
    copies = len(units)-1
    radius_factor = 1
    center_factor = 6
    multipliers = {1, modulus-1}
    for _, _, (h, hi, z) in SEEDS:
        ratio = hi*pow(h, -1, modulus) % modulus
        multipliers = group_growth(multipliers, ratio, modulus)
        radius_factor = radius_factor*pow(h, copies, modulus) % modulus
        center_factor = center_factor*pow(z, copies, modulus) % modulus
    assert multipliers == units
    # Two fixed copies of each padding block, then one gate per 5 and 7.
    radius_factor = radius_factor * (383*289)**2 % modulus
    center_factor = center_factor * (5960*4480)**2 * 2888 * 3760 % modulus
    for t in range(3):
        expected = {v for v in range(1, modulus, 2) if gcd(v, 9) == 3**t}
        amplitudes = {radius_factor*3**t*x*y % modulus
                      for x in (143,155) for y in (199,217)}
        center = center_factor * 12**t % modulus
        image = {(center + a*u) % modulus for a in amplitudes for u in multipliers}
        assert image == expected
        print(f"mod 2520, truncated 3-valuation {t}: {len(image)} classes")


def main():
    modulus = 88200
    group = {1,modulus-1}
    sizes = [len(group)]
    quotient = (14,12,24,16,3)
    assert quotient_coefficients(quotient, 3) == [0,11,6,0,0,0]
    assert quotient_coefficients(flip(quotient, (0,2)), 3) == [0,13,6,0,0,0]
    for rows, pair, (h, hi, z) in VALUATION_SEEDS:
        assert reads(rows) == (h, z) and reads(flip(rows, pair)) == (hi, z)
    assert reads(FRONT) == (289,4480)
    for rows, pair, (h,hi,z) in SEEDS:
        assert reads(rows) == (h,z)
        assert reads(flip(rows,pair)) == (hi,z)
        ratio = hi*pow(h,-1,modulus) % modulus
        group = group_growth(group,ratio,modulus)
        sizes.append(len(group))
    assert sizes == [2,840,5040,10080,20160]
    assert group == {x for x in range(modulus) if gcd(x,modulus) == 1}
    print("signed group orders at 88200:",sizes)
    print("six fixed-two-slot physical flips and the fixed front verified")
    check_residue_image()


if __name__ == "__main__":
    main()
