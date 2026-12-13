"""Verify the Selfridge orbit cube budget and the ternary simplex lifts."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, count, product, takewhile
from math import comb, isqrt


COEFFICIENT = 78557
RANKS = (2, 3, 6, 18, 36)


def simplex(d, n):
    return comb(n + d - 1, d)


def centered(s):
    return (s**3 - s) // 6


def v3(n):
    assert n
    exponent = 0
    while n % 3 == 0:
        exponent += 1
        n //= 3
    return exponent


def cubes(indices):
    return sum(x**3 for x in indices)


def cube_cover():
    for e, indices in {1: (11, 13, 33, 49), 5: (5, 50, 52, 131),
                       6: (68, 80, 125, 131), 11: (47, 392, 465)}.items():
        assert cubes(indices) == COEFFICIENT * 2**e
    for e, indices in {0: (20, 20, 27, 35), 2: (13, 42, 46, 52),
                       3: (16, 31, 52, 61, 61)}.items():
        assert cubes(indices) == COEFFICIENT * 2**e + 1
    target = 8 * COEFFICIENT + 1
    values = list(takewhile(lambda v: v <= target, (n**3 for n in count())))
    pair_sums = {a + b for a, b in combinations_with_replacement(values, 2)
                 if a + b <= target}
    assert not any(target - pair in pair_sums for pair in pair_sums)


def denominator_27_identity():
    q = 27
    slopes = (338, 351, 1120, 1155, 1842)
    offsets = (-5, 54, 5, 6, -6)
    assert sum(a**3 for a in slopes) == 6 * q**3 * COEFFICIENT
    assert sum(a*a*b for a,b in zip(slopes, offsets)) == 0
    assert sum(a*(3*b*b-q*q) for a,b in zip(slopes, offsets)) == 0
    assert sum(b**3-q*q*b for b in offsets) == 6*q**3
    for sign, first in ((1, 6), (-1, 15)):
        for j in range(4):
            m = 2**(first + 18*j)
            numerators = [a*m + sign*b for a,b in zip(slopes, offsets)]
            assert all(x % q == 0 for x in numerators)
            assert sum(centered(x//q) for x in numerators) == COEFFICIENT*m**3 + sign


def singleton_shape_counts():
    shapes = (
        (lambda n: simplex(3, n), 4, 7),
        (lambda n: n*(2*n*n + 1)//3, 4, 2),
        (lambda n: n**3, 5, 2),
        (lambda n: n*(5*n*n - 5*n + 2)//2, 5, 4),
        (lambda n: n*(9*n*n - 9*n + 2)//2, 5, 2),
    )
    for shape, minimum, expected in shapes:
        values = list(takewhile(lambda v: v <= COEFFICIENT, map(shape, count(1))))
        positions = {v: i for i, v in enumerate(values)}

        @cache
        def representations(total, length, first):
            if length == 1:
                return int(positions.get(total, -1) >= first)
            answer = 0
            for i in range(first, len(values)):
                if length * values[i] > total:
                    break
                answer += representations(total - values[i], length - 1, i)
            return answer

        assert all(representations(COEFFICIENT, k, 0) == 0 for k in range(1, minimum))
        assert representations(COEFFICIENT, minimum, 0) == expected


def mixed_simplex_counts():
    shelves = [list(takewhile(lambda value: value <= COEFFICIENT,
                              (simplex(d, n) for n in count()))) for d in RANKS]
    witnesses = []
    for indices in product(*(range(len(s)) for s in shelves[1:])):
        remainder = COEFFICIENT - sum(s[i] for s, i in zip(shelves[1:], indices))
        if remainder < 0:
            continue
        root = isqrt(8 * remainder + 1)
        if root**2 == 8 * remainder + 1:
            witnesses.append(((root - 1)//2, *indices))
    assert len(witnesses) == 164
    assert sum(all(indices) for indices in witnesses) == 89
    assert sum(indices[-1] == indices[-2] for indices in witnesses) == 31
    assert sum(indices[-1] == indices[-2] == 0 for indices in witnesses) == 8
    marked = (281, 8, 15, 2, 2)
    assert marked in witnesses
    assert tuple(simplex(d, n) for d, n in zip(RANKS, marked)) == (39621, 120, 38760, 19, 37)


def tetrahedral_packets():
    for a in range(1, 13):
        for t in range(2*a + 1):
            k = a * (3*a*a + 2*t*t)
            for m in (1, 3, 9, 27):
                indices = (a*m-1, a*m+1, (2*a-t)*m, (2*a+t)*m)
                assert sum(map(centered, indices)) == k*m**3
    for b in range(1, 35):
        for c in range(b, 35):
            a = isqrt(b*b + c*c)
            if a*a != b*b + c*c:
                continue
            h = (a+b+c)//2
            for m in (1, 3, 9, 27):
                indices = (b*m+1, c*m+1, a*m-1, 4*h*m)
                assert sum(map(centered, indices)) == h*h*(a + 10*h)*m**3
    for m in (1, 2, 3, 9, 27):
        assert sum(map(centered, (m+2, m-1, m-1, 7*m, 8*m))) == 143*m**3+1
    assert [d for d in range(1, COEFFICIENT + 1) if COEFFICIENT % d == 0] == [1, 17, 4621, 78557]
    for z in (2887, 53981):
        assert isqrt(z)**2 < z < (isqrt(z)+1)**2


def elliptic_obstruction():
    for p, expected in ((5, 4), (7, 8)):
        points = 1 + sum((y*y - x*(x*x-3*x+9)) % p == 0
                         for x in range(p) for y in range(p))
        assert points == expected
    for u, v in product(range(3), repeat=2):
        if u or v:
            assert (u**4 - u*u*v*v + v**4) % 3 == 1


def correlated_lifts():
    for n in range(1, 28):
        for d in range(1, 38):
            value = simplex(d, n)
            baseline = 2 + v3(value * d * n * (n+d))
            for j in range(3):
                factor = 3**(j+1)
                new = simplex(factor*d, factor*n)
                assert v3(new-value) == baseline + 3*j
                value = new
    indices = (281, 8, 15, 2, 2)
    value = COEFFICIENT
    for j in range(4):
        factor = 3**(j+1)
        new = sum(simplex(factor*d, factor*n) for d, n in zip(RANKS, indices))
        assert v3(new-value) == 3 + 3*j
        value = new


def five_cube_slopes(target):
    """All sorted nonnegative five-tuples of cubes with the prescribed sum."""
    cubes_by_index = list(takewhile(lambda z: z <= target, (n**3 for n in count())))
    pairs = defaultdict(list)
    for i, u in enumerate(cubes_by_index):
        if 2*u > target:
            break
        for j in range(i, len(cubes_by_index)):
            total = u + cubes_by_index[j]
            if total > target:
                break
            pairs[total].append((i, j))
    for i, u in enumerate(cubes_by_index):
        if 5*u > target:
            break
        for j in range(i, len(cubes_by_index)):
            v = cubes_by_index[j]
            if u + 4*v > target:
                break
            remainder = target - u - v
            for k in range(j, len(cubes_by_index)):
                w = cubes_by_index[k]
                if 3*w > remainder:
                    break
                for lo, hi in pairs.get(remainder - w, ()):
                    if lo >= k:
                        yield (i, j, k, lo, hi)


@cache
def static_sum(target, slots):
    if target < 0:
        return False
    if target == 0 or slots == 0:
        return target == 0
    for s in count(1):
        value = centered(s)
        if value > target:
            return False
        if static_sum(target - value, slots - 1):
            return True


def possible_offsets(slopes, q, residue):
    """Check unbounded integral shifts on the selected dyadic phase."""
    moving = [a for a in reversed(slopes) if a]
    static = len(slopes) - len(moving)
    initial = q*q*sum(moving)
    if initial % 3:
        return False

    def choose(i, remaining, quadratic, constants):
        if i == len(moving):
            numerator = 6*q**3 - constants
            return (remaining == 0 and quadratic == 0 and numerator % (6*q**3) == 0
                    and static_sum(numerator // (6*q**3), static))
        a = moving[i]
        bound = isqrt(remaining // (3*a))
        first = -bound + (bound - a*residue) % q
        for b in range(first, bound + 1, q):
            if choose(i+1, remaining - 3*a*b*b,
                      quadratic + a*a*b, constants + b**3 - q*q*b):
                return True
        return False

    return choose(0, initial, 0, 0)


def affine_search(q, last):
    if q < 1 or not q % 2 or last < 0:
        raise ValueError("Use an odd positive denominator and a nonnegative exponent.")
    phases = []
    phase = 1 % q
    while phase not in phases:
        phases.append(phase)
        phase = 2*phase % q
    known = (18, 39, 48, 71, 206, 177, 306, 789, 667, 1216, 3087, 2565, 4984)
    for e in range(last + 1):
        candidates = found = 0
        for slopes in five_cube_slopes(6 * COEFFICIENT * 2**e * q**3):
            candidates += 1
            if any(possible_offsets(slopes, q, residue) for residue in phases):
                found += 1
        if q == 1 and e < len(known):
            assert candidates == known[e] and found == 0
        if e == 0 and q in (3, 9, 27):
            expected = {3: (493, 0), 9: (4453, 0), 27: (39179, 1)}
            assert (candidates, found) == expected[q]
        print(f"denominator {q}, exponent {e}: {candidates} slope tuples, {found} viable")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--denominator", type=int, default=1)
    parser.add_argument("--through", type=int, help="run the optional exhaustive affine search through this exponent")
    args = parser.parse_args()
    if args.through is not None:
        affine_search(args.denominator, args.through)
    cube_cover()
    denominator_27_identity()
    clock = [(COEFFICIENT * pow(2, e, 121) + 1) % 121 for e in range(110)]
    assert len(set(clock)) == 110
    assert [e for e, residue in enumerate(clock) if residue in (96, 107)] == [38, 98]
    assert [j for j in range(55) if clock[(18 + 54*j) % 110] in (96, 107)] == [30, 35]
    singleton_shape_counts()
    mixed_simplex_counts()
    tetrahedral_packets()
    elliptic_obstruction()
    correlated_lifts()
    print("Verified the sharp cube budget, denominator-27 tetrahedral identity, five Platonic minima, 164 mixed tuples, and ternary lifts.")
