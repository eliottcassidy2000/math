"""Exact controls for TETRA.md. Run with Python 3, with no dependencies."""

from itertools import combinations_with_replacement
from math import isqrt


def tetra(index):
    return index * (index + 1) * (index + 2) // 6


def inert_primes_even(value):
    n = abs(value)
    assert n % 2
    d = 3
    while d * d <= n:
        exponent = 0
        while n % d == 0:
            n //= d
            exponent += 1
        if d % 8 in (3, 5) and exponent % 2:
            return False
        d += 2
    return n % 8 not in (3, 5)


def reduced_norm_witness(value):
    # Multiply by powers of 3+sqrt(8) to put the positive embedding
    # between sqrt(|value|) and (3+sqrt(8))*sqrt(|value|).
    # Then the conjugate has smaller absolute value, and
    # y=(embedding-conjugate)/(4*sqrt(2)) lies in this search interval.
    limit = 2 * (isqrt(abs(value)) + 1)
    for y in range(limit + 1):
        x2 = value + 8 * y * y
        if x2 >= 0 and isqrt(x2) ** 2 == x2:
            return isqrt(x2), y
    return None


def lift(x, y):
    return 3 * x + 8 * y, x + 3 * y


def check_norms():
    for gap in range(-2000, 2001):
        value = 8 * gap + 1
        root = reduced_norm_witness(value)
        assert (root is not None) == inert_primes_even(value)
        if root is None:
            continue
        x, y = root
        for _ in range(8):
            x, y = lift(x, y)
            k = (x - 1) // 2
            assert x % 2 and x * x - 8 * y * y == value
            if k >= 2 and y >= 3:
                assert tetra(k) + tetra(y - 2) - tetra(k - 1) - tetra(y) == gap
    first_miss = next(
        g for g in range(1, 100)
        if not inert_primes_even(8 * g + 1) and not inert_primes_even(1 - 8 * g)
    )
    assert first_miss == 7
    for gap in range(7, 10000, 225):
        assert not inert_primes_even(8 * gap + 1)
        assert not inert_primes_even(1 - 8 * gap)
    assert tetra(7) + tetra(6) == tetra(8) + tetra(4) == 140


def check_blocks():
    fillers = [tetra(i) for i in range(5)]
    three_rows = {sum(triple) for triple in combinations_with_replacement(fillers, 3)}
    misses = [i for i in range(32) if i not in three_rows]
    assert misses == [7, 13, 16, 17, 19, 23, 26, 27, 29]
    assert all(i - 5 in three_rows for i in misses)
    first_misses = [
        next(i for i in range(33) if i not in three_rows and i - gap not in three_rows)
        for gap in range(8)
    ]
    assert first_misses == [7, 17, 19, 16, 17, 32, 13, 23]
    x, y = 13, 4
    first_starts = []
    for _ in range(12):
        k = (x - 1) // 2
        lo = tetra(k - 1) + tetra(y)
        hi = tetra(k) + tetra(y - 2)
        assert hi == lo + 5
        assert all(i in three_rows or i - 5 in three_rows for i in range(32))
        first_starts.append(lo)
        x, y = lift(x, y)
    assert first_starts[:2] == [55, 10065]
    print("First missing offsets for g=0..7:", first_misses)
    print("First two gap-five blocks: [55,86] and [10065,10096].")


def check_general_edit():
    for r in range(1, 9):
        for s in range(1, 9):
            for a in range(15):
                for b in range(16):
                    u, v = 2 * a + r + 2, 2 * b + s + 2
                    gap = (tetra(a + r) - tetra(a)) - (tetra(b + s) - tetra(b))
                    constant, remainder = divmod(s**3 - 4 * s - r**3 + 4 * r, 3)
                    assert remainder == 0
                    assert (r * u) ** 2 - r * s * v**2 == r * (8 * gap + constant)


def base_pairs(gap):
    if gap == 7:
        x, y = 25, 15
        while True:
            a, b = (x - 3) // 2, (y - 5) // 2
            yield (a + 1, b), (a, b + 3)
            x, y = 2 * x + 3 * y, x + 2 * y
    signed_gap = gap if inert_primes_even(8 * gap + 1) else -gap
    root = reduced_norm_witness(8 * signed_gap + 1)
    if root is None:
        raise ValueError("gap outside the two-row construction")
    x, y = root
    while True:
        k = (x - 1) // 2
        if k >= 2 and y >= 3:
            left, right = (k - 1, y), (k, y - 2)
            yield (left, right) if signed_gap >= 0 else (right, left)
        x, y = lift(x, y)


def index_in_lane(start, step, budget):
    lo, hi = 0, 1
    while tetra(start + step * hi) - tetra(start) <= budget:
        hi *= 2
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if tetra(start + step * mid) - tetra(start) <= budget:
            lo = mid
        else:
            hi = mid
    return start + step * lo


def prescribe(target, gap, modulus, residue):
    selected = None
    for low, high in base_pairs(gap):
        base = sum(map(tetra, low))
        if base > target // 2:
            break
        selected = low, high, base
    if selected is None:
        raise ValueError("target below first applicable Pell base")
    low, high, base = selected
    step = 6 * modulus
    lane = {tetra(i) % modulus: i for i in reversed(range(1, step + 1))}
    needed = (residue - base - tetra(1)) % modulus
    a, b = next((x, lane[(needed - s) % modulus]) for s, x in lane.items()
                if (needed - s) % modulus in lane)
    starts = [a, b, 1]
    budget = target - base - sum(map(tetra, starts))
    if budget < 0:
        raise ValueError("target below reserved fillers")
    fillers = []
    for i in starts:
        choice = index_in_lane(i, step, budget)
        budget -= tetra(choice) - tetra(i)
        fillers.append(choice)
    return (*low, *fillers), (*high, *fillers), budget


def check_prescription():
    for gap in (1, 4, 5, 7, 21):
        for modulus in (1, 2, 6, 17, 30):
            for target in (10**15 + 11, 10**45 + 79):
                for residue in range(modulus):
                    low, high, slack = prescribe(target, gap, modulus, residue)
                    height = sum(map(tetra, low))
                    assert min(*low, *high) > 0
                    assert height + slack == target and slack >= 0
                    assert height % modulus == residue
                    assert sum(map(tetra, high)) - height == gap
                    assert high[2:] == low[2:]


if __name__ == "__main__":
    check_norms()
    check_blocks()
    check_general_edit()
    check_prescription()
    print("4,001 signed norm decisions and 15,360 general-edit identities agree.")
    print("560 prescribed five-positive-term pairs agree on gap, starting residue and slack.")
