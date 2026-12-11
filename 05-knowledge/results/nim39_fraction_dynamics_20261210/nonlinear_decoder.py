"""Exact binary certificates for local right inverses on the 17- and 257-cycles."""

from collections import defaultdict
from itertools import combinations, product

from pentad_automata import divide, inverse_mod, multiply, remainder


def bits(word):
    while word:
        bit = word & -word
        yield bit.bit_length() - 1
        word ^= bit


def shift(word, places, n):
    places %= n
    return ((word << places) | (word >> (n - places))) & ((1 << n) - 1)


def insert(pivots, row):
    """Use bit zero for the right hand side; 1 is the inconsistent row."""
    while row > 1:
        pivot = row.bit_length() - 1
        if pivot not in pivots:
            pivots[pivot] = row
            return True
        row ^= pivots[pivot]
    return row == 0


def solve(rows):
    pivots = {}
    for coefficients, target in rows:
        if not insert(pivots, (coefficients << 1) | target):
            return None
    solution = 0
    for pivot, row in sorted(pivots.items()):
        if ((row >> 1) & solution).bit_count() % 2 != (row & 1):
            solution |= 1 << (pivot - 1)
    return solution


def basis(words):
    pivots = {}
    for word in words:
        assert insert(pivots, word << 1)
    return [row >> 1 for row in pivots.values()]


def seventeen():
    n = 17
    for c, i, linear_radius, unrestricted_radius in [
        (4, 1, 3, 3), (8, 2, 4, 3), (5, 3, 4, 3), (7, 6, 2, 2)
    ]:
        taps = [0, i, c, n-i, n-c]
        rule = sum(1 << j for j in taps)
        words = [0]
        for v in basis(shift(rule, j, n) for j in range(n)):
            words.extend([x ^ v for x in words])
        assert len(words) == 512

        def equations(radius, degree):
            width = 2*radius + 1
            window = (1 << width) - 1
            masks = [v for v in range(window + 1) if v.bit_count() <= degree]
            for y in words:
                patches = [shift(y, radius + j, n) & window for j in taps]
                if degree == width:
                    row = 0
                    for patch in patches:
                        row ^= 1 << patch
                else:
                    row = sum(1 << k for k, v in enumerate(masks)
                              if sum((patch & v) == v for patch in patches) % 2)
                yield row, y & 1

        assert solve(equations(linear_radius - 1, 1)) is None
        assert solve(equations(linear_radius, 1)) is not None
        smaller = unrestricted_radius - 1
        assert solve(equations(smaller, 2*smaller + 1)) is None
        assert solve(equations(unrestricted_radius, 2)) is not None
        if (c, i) == (8, 2):
            reflected_pairs = [(-2, -1), (-2, 0), (-1, 0), (-3, 1), (-2, 1), (-3, 2)]

            def example(y, site):
                def bit(offset):
                    return (y >> ((site + offset) % n)) & 1

                value = bit(-1) ^ bit(0) ^ bit(1)
                for a, b in reflected_pairs:
                    value ^= (bit(a) & bit(b)) ^ (bit(-a) & bit(-b))
                return value

            assert all(sum(example(y, -j) for j in taps) % 2 == (y & 1) for y in words)
        print(f"17 taps ±{i}, ±{c}: linear {linear_radius}, Boolean {unrestricted_radius}")


N = 257
C = 8
F = sum(1 << j for j in (0, 3, 8, 13, 16))
K = 16
MODULUS = (1 << N) | 1
H, REM = divide(MODULUS, F)
assert REM == 0
MASK = (1 << N) - 1


def rotate(word, places):
    return shift(word, places, N)


def allowed_columns(radius):
    """Generate the equivariant Boolean phase coefficients allowed by locality."""
    seen_words = set()
    by_support = defaultdict(set)
    length = N - 2*radius - 1 - K
    for a in range(1, 1 << K):
        word = multiply(H, a)
        if word in seen_words:
            continue
        seen_words.update(rotate(word, j) for j in range(N))
        allowed = MASK
        for j in range(length):
            allowed &= MASK ^ rotate(word, -(K + radius + 1 + j))
        subset = allowed
        while subset:
            canonical, places = min((rotate(subset, j), j) for j in range(N))
            by_support[canonical].add(rotate(word, places))
            subset = (subset - 1) & allowed
    assert len(seen_words) == (1 << K) - 1
    columns = [(t, v) for t, choices in sorted(by_support.items())
               for v in basis(sorted(choices))]
    return by_support, columns


def orbit_value(subset, coefficient, word):
    hits = MASK
    for site in bits(subset):
        hits &= rotate(word, -site)
    value = 0
    for j in bits(hits):
        value ^= rotate(coefficient, j)
    return value


def obstruction_115():
    supports, columns = allowed_columns(115)
    assert len(supports) == 83 and len(columns) == 124
    assert max(t.bit_count() for t in supports) == 6
    pivots = {}
    for x in [0] + [1 << i for i in range(18)]:
        differences = [orbit_value(t, v, x) ^ orbit_value(t, v, x ^ H)
                       for t, v in columns]
        target = rotate(H, C)
        for j in range(K):
            row = sum(1 << (i+1) for i, value in enumerate(differences) if value >> j & 1)
            if not insert(pivots, row | ((target >> j) & 1)):
                print(f"257 radius 115: 83 supports, 124 columns, contradictory Boolean system")
                return
    raise AssertionError("the phase conditions must be inconsistent")


def quadratic_116():
    radius = 116
    # Global linear section has multiplier X^C / F modulo H.
    section = remainder(multiply(1 << C, inverse_mod(F, H)), H)
    impulse = remainder(multiply(section, F), MODULUS)
    assert remainder(multiply(F, section) ^ (1 << C), H) == 0
    pulse = list(bits(F))
    code_basis = [[j + t for t in pulse] for j in range(N-K)]
    # Each pair (a,b) in a word contributes the low-index reading of the
    # kernel vector transported to the start of its shorter directed arc.
    kernel_at = [sum((((H << k) >> ((-a) % N)) & 1) << k for k in range(K))
                 for a in range(N)]

    def pair_row(pairs):
        row = 0
        for a, b in pairs:
            distance = (b-a) % N
            if not distance:
                continue
            if distance > N//2:
                a, distance = b, N-distance
            row ^= kernel_at[a] << ((distance-1)*K)
        return row

    rows = []
    for j in range(radius + 1, N-radius-K):
        hidden = [j + t for t in pulse]
        rows.append((pair_row(combinations(hidden, 2)), (impulse >> ((-j) % N)) & 1))
        rows.extend((pair_row(product(hidden, word)), 0) for word in code_basis)
    assert len(rows) == 1936
    solution = solve(rows)
    assert solution is not None and solution.bit_count() == 844
    assert all((a & solution).bit_count() % 2 == b for a,b in rows)
    print("257 radius 116: quadratic section satisfies all 1936 locality equations")


if __name__ == "__main__":
    seventeen()
    obstruction_115()
    quadratic_116()
