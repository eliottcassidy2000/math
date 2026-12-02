"""Eliminate all three-parent count vectors remaining in SQUARE-MOMENTS.md."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt


def normalized_orbit(windings, p):
    """Canonicalize common scaling and sign, choosing one representative equal to 1."""
    options = []
    for winding in windings:
        inverse = pow(winding, -1, p)
        values = [(a * inverse) % p for a in windings]
        options.append(tuple(sorted(min(x, p - x) for x in values)))
    return min(options)


def candidate_triples(p):
    if p < 64:
        return {(1, a, b) for a, b in combinations(range(2, p // 2 + 1), 2)
                if normalized_orbit((1, a, b), p) == (1, a, b)}
    short = isqrt(p)
    choices = set()
    for a, b, c in combinations(range(1, min(p // 2, short + 8) + 1), 3):
        if b > short or gcd(gcd(a, b), c) != 1:
            continue
        # D(a,b,c) expressed with denominator b*c. Equation (1) is necessary.
        numerator = b * c - gcd(a, b) * c - b * (gcd(a, c) + gcd(b, c) - 2)
        if p * numerator <= 4 * (a + b + c) * b * c:
            choices.add(normalized_orbit((a, b, c), p))
    return choices


def relative_carries(windings, p):
    points = set()
    inverses = [pow(a, -1, p) for a in windings]
    for y in range(1, p // 2 + 1):
        slopes = [((a * y + p // 2) // p) * inv for a, inv in zip(windings, inverses)]
        t = pow(y, -1, p)
        points.add(((slopes[0] - slopes[1]) * t % p, (slopes[0] - slopes[2]) * t % p))
    return points


def constraints_on_quadratic_part(points, p):
    """Eliminate the unknown coefficients of 1, X, Y by row operations."""
    pivots = {}
    for x, y in points:
        row = [1, x, y, x * x % p, x * y % p, y * y % p]
        for i in range(6):
            coefficient = row[i]
            if not coefficient:
                continue
            if i not in pivots:
                inverse = pow(coefficient, -1, p)
                pivots[i] = [t * inverse % p for t in row]
                if len(pivots) == 6:
                    return None  # No nonzero conic vanishes at these points.
                break
            earlier = pivots[i]
            for j in range(i, 6):
                row[j] = (row[j] - coefficient * earlier[j]) % p
    return [row[3:] for i, row in pivots.items() if i >= 3]


def required_singletons(points, p):
    forced = set()
    for x, y in points:
        slopes = Counter()
        for u, v in points:
            if (x, y) != (u, v):
                m = None if x == u else (v - y) * pow(u - x, -1, p) % p
                slopes[m] += 1
        for m, other_points in slopes.items():
            if m in (None, 0, 1):
                if other_points >= 2:
                    # Vertical, horizontal, diagonal move just one parent relative to two.
                    forced.add({None: 2, 0: 1, 1: 0}[m])
            elif other_points >= 3:
                return None  # Four distinct points with three different slopes.
        if len(forced) >= 2:
            return None  # The remaining parent would have p-1 children.
    return forced


def check_prime(p):
    candidates = candidate_triples(p)
    conic_count = 0
    line_count = 0
    survivors = 0
    for windings in candidates:
        points = relative_carries(windings, p)
        constraints = constraints_on_quadratic_part(points, p)
        if constraints is None:
            continue
        conic_count += 1
        forced = required_singletons(points, p)
        if forced is None:
            continue
        line_count += 1
        for n2 in range(1, p - 1):
            for n3 in range(1, p - 1):
                n1 = p + 1 - n2 - n3
                if not 1 <= n1 <= p - 2:
                    continue
                counts = (n1, n2, n3)
                if any(counts[i] != 1 for i in forced):
                    continue
                q = (n2 * (1 - n2), -2 * n2 * n3, n3 * (1 - n3))
                if all(sum(a * b for a, b in zip(q, row)) % p == 0 for row in constraints):
                    survivors += 1
    return len(candidates), conic_count, line_count, survivors


def main():
    totals = [0, 0, 0, 0]
    primes = 0
    for p in range(11, 1024, 2):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        result = check_prime(p)
        primes += 1
        totals = [a + b for a, b in zip(totals, result)]
        if result[-1]:
            raise AssertionError((p, result))
    # The moment filters alone have a real survivor at seven.
    control = check_prime(7)
    if control != (1, 1, 1, 3):
        raise AssertionError(control)
    print("primes, candidate orbits, conic survivors, line survivors, final count vectors")
    print(primes, *totals)
    print("septimal moment control", *control)


if __name__ == "__main__":
    main()
