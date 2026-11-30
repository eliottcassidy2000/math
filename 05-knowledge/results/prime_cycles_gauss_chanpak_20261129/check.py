"""Exact controls for prime-cycle slopes, Hamilton paths, and lattice disks."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import comb, gcd, isqrt


def check(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label}: got {actual!r}, expected {expected!r}")


# Vertex i has the following out-neighbors. Every closed walk visits 0.
FOUR = ((1,), (2, 3), (0, 3), (0,))


def tournament(order, mask):
    out = [set() for _ in range(order)]
    for index, (i, j) in enumerate(combinations(range(order), 2)):
        tail, head = (i, j) if mask >> index & 1 else (j, i)
        out[tail].add(head)
    return out


def determinant(out, marked=False):
    """Leibniz expansion of det(I-uXA), keyed by the u,x,y degrees."""
    polynomial = Counter()
    for perm in permutations(range(len(out))):
        moving = [i for i, j in enumerate(perm) if i != j]
        if any(perm[i] not in out[i] for i in moving):
            continue
        inversions = sum(a > b for a, b in combinations(perm, 2))
        term = (len(moving), int(marked and 2 in moving), int(marked and 3 in moving))
        polynomial[term] += (-1) ** (inversions + len(moving))
    return {degree: coeff for degree, coeff in polynomial.items() if coeff}


def hamilton_count(out):
    return sum(all(v in out[u] for u, v in zip(p, p[1:]))
               for p in permutations(range(len(out))))


def odd_cycle_packs(out):
    """Count packs of vertex-disjoint simple odd cycles by number of cycles."""
    n = len(out)
    packs = Counter({(0, 0): 1})
    for length in range(3, n + 1, 2):
        for vertices in combinations(range(n), length):
            support = sum(1 << i for i in vertices)
            # Starting at the least vertex selects exactly one cyclic rotation.
            for tail in permutations(vertices[1:]):
                cycle = (vertices[0],) + tail
                if all(v in out[u] for u, v in zip(cycle, cycle[1:] + cycle[:1])):
                    additions = Counter()
                    for (used, size), count in packs.items():
                        if not used & support:
                            additions[used | support, size + 1] += count
                    packs.update(additions)
    by_size = Counter()
    for (_, size), count in packs.items():
        by_size[size] += count
    return by_size


def check_packs(out, expected=None):
    by_size = odd_cycle_packs(out)
    if expected is not None:
        check(by_size, expected, "odd-cycle pack sizes")
    weighted = sum(2**size * count for size, count in by_size.items())
    check(weighted, hamilton_count(out), "marked zeta coefficient versus permutations")
    return weighted


def check_small_orders():
    # All labeled tournaments of positive order <=5, with no inherited filters.
    tested = 0
    for order in range(1, 6):
        fibers = {}
        for mask in range(1 << comb(order, 2)):
            out = tournament(order, mask)
            count = check_packs(out)
            signature = tuple(sorted(determinant(out).items()))
            check(count, fibers.setdefault(signature, count), "H within scalar zeta fiber")
            tested += 1
    return tested


def prime_word(word):
    return all(word != word[:d] * (len(word) // d)
               for d in range(1, len(word)) if len(word) % d == 0)


def prime_bidegrees(limit):
    """DFS over vertex walks from 0; inspect every return before continuing."""
    orbits = set()

    def walk(path, weight):
        for vertex in FOUR[path[-1]]:
            new_weight = weight + (vertex in (2, 3))
            if new_weight > limit:
                continue
            if vertex == 0 and prime_word(path):
                orbits.add(min(path[i:] + path[:i] for i in range(len(path))))
            walk(path + (vertex,), new_weight)

    walk((0,), 0)
    return Counter((p.count(2), p.count(3)) for p in orbits)


@cache
def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(d) for d in range(1, n) if n % d == 0)


def log_coefficient(a, b):
    """[x^a y^b] -log(1-x-y-xy) via multinomial expansion."""
    result = Fraction()
    for diagonal in range(min(a, b) + 1):
        k = a + b - diagonal
        choices = comb(k, diagonal) * comb(k - diagonal, a - diagonal)
        result += Fraction(choices, k)
    return result


def check_orbits(limit):
    counts = prime_bidegrees(limit)
    for q in range(1, limit + 1):
        for a in range(q + 1):
            b = q - a
            common = gcd(a, b)
            predicted = sum(Fraction(mobius(d), d) * log_coefficient(a // d, b // d)
                            for d in range(1, common + 1) if common % d == 0)
            check(counts[a, b], predicted, f"prime multiplicity at {(a,b)}")

        slopes = {Fraction(b, a + b) for a, b in counts if a + b <= q}
        farey = {Fraction(h, k) for k in range(1, q + 1) for h in range(k + 1)}
        check(slopes, farey, f"Farey order {q}")
        # Check denominator multiplicities and the first Fourier mode independently.
        denominator_sizes = Counter(r.denominator for r in slopes if r)
        expected_sizes = {k: sum(gcd(h, k) == 1 for h in range(1, k + 1))
                          for k in range(1, q + 1)}
        check(denominator_sizes, expected_sizes, f"primitive roots at order {q}")
        # 17 is a primitive root modulo the prime 2521, and lcm(1,...,10)=2520.
        residue = sum(pow(17, 2520 * r.numerator // r.denominator, 2521)
                      for r in slopes if r) % 2521
        check(residue, sum(mobius(k) for k in range(1, q + 1)) % 2521,
              f"finite-field Farey harmonic at order {q}")
    x, y = (0, 1, 2), (0, 1, 3)
    check(prime_word(x+x+y+y), True, "XXYY primitive")
    check(prime_word(x+y+x+y), False, "XYXY square")
    for radius in range(1, limit * 2 // 3 + 1):
        interior = sum(a > 0 and b > 0 and a*a + b*b <= radius*radius for a, b in counts)
        check(1 + 4*radius + 4*interior, 1 + disk(radius), f"prime support disk {radius}")
    return sum(counts.values()), len(counts)


@cache
def disk(radius, scale=1, visible=False):
    """Scan nonzero lattice points at rational radius radius/scale exactly."""
    bound = radius // scale
    return sum((x != 0 or y != 0) and (x*x+y*y)*scale*scale <= radius*radius
               and (not visible or gcd(x, y) == 1)
               for x in range(-bound, bound+1) for y in range(-bound, bound+1))


def gcd_histogram(radius):
    """Symmetry-weighted first-quadrant scan of the closed disk, excluding 0."""
    counts = Counter()
    for x in range(radius + 1):
        for y in range(isqrt(radius*radius - x*x) + 1):
            if x or y:
                counts[gcd(x, y)] += (2 if x else 1) * (2 if y else 1)
    return counts


def check_disks():
    cases = 0
    for radius in (*range(26), 31, 42, 63, 100):
        counts = gcd_histogram(radius)
        baseline = disk(radius) - disk(radius, 2) - disk(radius, 7, True) - disk(radius, 21, True)
        for extra in ((), (5,), (5, 25)):
            holes = {7, 21, *extra}
            direct = sum(n for g, n in counts.items() if g % 2 and g not in holes)
            check(direct, baseline - sum(disk(radius, g, True) for g in extra),
                  f"gcd disk radius={radius}, additional synthetic holes={extra}")
            cases += 1
    return cases


def main():
    check(determinant(FOUR, marked=True),
          {(0, 0, 0): 1, (3, 1, 0): -1, (3, 0, 1): -1, (4, 1, 1): -1},
          "marked four-vertex determinant")
    check(check_packs(FOUR, {0: 1, 1: 2}), 5, "four-vertex Hamilton count")
    for mask, count in ((73, 13), (83, 17)):
        out = tournament(6, mask)
        packs = {0: 1, 1: 6} if mask == 73 else {0: 1, 1: 6, 2: 1}
        check(check_packs(out, packs), count, f"H for mask {mask}")
        check(determinant(out), {(0, 0, 0): 1, (3, 0, 0): -4,
                                  (4, 0, 0): -3, (5, 0, 0): -2},
              f"scalar determinant for mask {mask}")
    orbits, degrees = check_orbits(10)
    print(f"All {check_small_orders()} labeled tournaments of orders 1 through 5: odd packs agree with H, scalar zeta fibers have constant H")
    print("H(T4)=5; masks 73 and 83 give H=13,17 with identical scalar zeta")
    print(f"{orbits} primitive T4 orbits, {degrees} bidegrees, cost <=10; all multiplicities and Farey sets agree")
    print(f"{check_disks()} exact gcd-filtered disk checks, including mock holes 5 and 25")


if __name__ == "__main__":
    main()
