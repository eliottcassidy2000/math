"""Replay the fraction games using residue actions, physical boards, and mex."""

from functools import cache
from itertools import product
from math import gcd


def mex(values):
    result = 0
    while result in values:
        result += 1
    return result


def cycle_types(modulus, multiplier):
    representatives = set(range(1, (modulus + 1) // 2))
    result = []
    while representatives:
        root = min(representatives)
        point = root
        length = 0
        while True:
            representatives.remove(min(point, modulus - point))
            point = point * multiplier % modulus
            length += 1
            if point in (root, modulus - root):
                break
        result.append((modulus // gcd(root, modulus), length, 1 if point == root else -1))
    return sorted(result)


def capacity(length, sign, precision):
    two_part = length & -length
    if sign < 0:
        return precision * two_part
    if two_part == 1:
        return 1
    return (precision + 1) * two_part // 2


def observed_height(length, sign, precision):
    # The shift orbit of a coordinate seed spans the module. If the seed
    # becomes periodic at t, every vector is periodic after at most t steps.
    modulus = 1 << precision
    state = (1,) + (0,) * (length - 1)
    seen = {}
    while state not in seen:
        seen[state] = len(seen)
        neighbors = state[1:] + (sign * state[0],)
        state = tuple((x - y) % modulus for x, y in zip(state, neighbors))
    return seen[state]


def check_signed_cycles():
    mod19 = {11: (3, 1), 7: (3, 1), 8: (3, -1), 12: (3, -1)}
    for multiplier, signed_type in mod19.items():
        assert cycle_types(19, multiplier) == [(19, *signed_type)] * 3
    assert cycle_types(19, 2) == [(19, 9, -1)]
    types39 = cycle_types(39, 2)
    assert types39 == [(3, 1, -1), (13, 6, -1), (39, 12, 1)]
    for length, sign, precision in product([1, 2, 3, 4, 5, 6, 8, 9, 10, 12], [-1, 1], range(1, 7)):
        assert observed_height(length, sign, precision) == capacity(length, sign, precision)
    losing = []
    for precision in range(1, 101):
        a, b, c = [capacity(length, sign, precision) for _, length, sign in types39]
        if a ^ b ^ c == 0:
            losing.append(precision)
    assert losing == [2]
    print("Signed cycles: 120 direct orbit checks; (1,-),(6,-),(12,+) at 39; only k=2 loses through 100.")


def fraction_moves(n, rule):
    numerator, denominator = rule
    while n % denominator == 0:
        n = n // denominator * numerator
        yield n


def check_fraction_heaps():
    # Both rules produce 5; the two denominators are supported on distinct primes.
    independent = ((5, 4), (25, 3))

    @cache
    def grundy(n):
        return mex({grundy(m) for rule in independent for m in fraction_moves(n, rule)})

    for i, j in product(range(7), repeat=2):
        for spare in range(2):
            assert grundy(4**i * 3**j * 2**spare) == i ^ j

    @cache
    def coupled(n):
        return mex({coupled(m) for rule in ((3, 2), (1, 3)) for m in fraction_moves(n, rule)})

    assert coupled(2) == 0
    print("Integer fractions: 98 direct mex positions and the denominator-production counterexample.")


def priority_run(n, rules):
    # All examples passed here have bounded orbits, including divergent cycles.
    seen = set()
    counts = [0] * len(rules)
    while n not in seen:
        seen.add(n)
        for index, (a, b) in enumerate(rules):
            if n % b == 0:
                n = n // b * a
                counts[index] += 1
                break
        else:
            return tuple(counts)
    return None


def check_priority():
    rules = ((5, 6), (2, 25))
    for x, y, z in product(range(6), repeat=3):
        n = 2**x * 3**y * 5**z
        counts = priority_run(n, rules)
        assert priority_run(n, rules[::-1]) == counts[::-1]
        # Each firing here strictly lowers the sum of the tested valuations.
        # Enumerate proposed blocker counts up to that known time bound.
        limit = x + y + z
        blockers = [
            (s, t) for s, t in product(range(limit + 1), repeat=2)
            if (x + t - s < 1 or y - s < 1) and z + s - 2*t < 2
        ]
        assert counts in blockers
        assert all(counts[0] <= s and counts[1] <= t for s, t in blockers)
    for n in range(1, 121):
        infinite = n % 5 == 0 or n % 6 == 0
        rules = ((5, 6), (6, 5))
        assert (priority_run(n, rules) is None) == infinite
        assert (priority_run(n, rules[::-1]) is None) == infinite
    shared = ((1, 4), (3, 2), (2, 3))
    assert priority_run(2, shared) is None
    assert priority_run(4, shared) == (1, 0, 0)
    assert priority_run(4, (shared[1], shared[0], shared[2])) is None
    print("Ordered FRACTRAN: 216 least-blocker checks, 120 divisibility inputs in both orders, and shared-guard witness.")


def shifted(bits, size, axis, offset, cube):
    result = 0
    while bits:
        bit = bits & -bits
        row, col = divmod(bit.bit_length() - 1, size)
        if axis == 0:
            row = row ^ offset if cube else (row + offset) % size
        else:
            col = col ^ offset if cube else (col + offset) % size
        result |= 1 << (size * row + col)
        bits -= bit
    return result


def check_cube(size):
    @cache
    def options(bits, axis):
        pending = [bits]
        reached = set()
        while pending:
            current = pending.pop()
            for step in range(1, size):
                nxt = current ^ shifted(current, size, axis, step, True)
                if nxt not in reached:
                    reached.add(nxt)
                    if nxt:
                        pending.append(nxt)
        return reached

    @cache
    def grundy(bits):
        if not bits:
            return 0
        children = options(bits, 0) | options(bits, 1)
        value = mex({grundy(child) for child in children})
        rows = {index // size for index in range(size**2) if bits >> index & 1}
        cols = {index % size for index in range(size**2) if bits >> index & 1}
        i = size.bit_length() - len(rows).bit_length()
        j = size.bit_length() - len(cols).bit_length()
        assert value == 1 + (i ^ j)
        return value

    assert grundy(1) == 1
    print(f"Cube {size}x{size}: checked {grundy.cache_info().currsize - 1} physical nonzero boards.")


def check_cyclic(size, seeds):
    def difference(board, axis):
        return board ^ shifted(board, size, axis, 1, False)

    def surviving_powers(bits, axis):
        states = [bits]
        while (nxt := difference(states[-1], axis)):
            states.append(nxt)
        return states

    @cache
    def grundy(bits):
        if not bits:
            return 0
        row = surviving_powers(bits, 0)
        col = surviving_powers(bits, 1)
        children = {0, *row[1:], *col[1:]}
        value = mex({grundy(child) for child in children})
        if len(surviving_powers(row[-1], 1)) == len(col):
            assert value == 1 + ((len(row) - 1) ^ (len(col) - 1))
        return value

    for seed in seeds:
        grundy(seed)
    if size == 2:
        hostile = difference(1, 0) ^ difference(1, 1)
        assert grundy(hostile) == 2
    assert grundy(1) == 1
    print(f"Cyclic {size}x{size}: checked {grundy.cache_info().currsize - 1} nonzero physical boards.")


def check_carry_packets():
    from functools import reduce
    from operator import xor

    for coeff in product(range(8), repeat=3):
        if not any(coeff):
            continue
        least = min(c & -c for c in coeff if c)
        predicted_neutral = sum((c & -c) == least for c in coeff) % 2 == 0
        for run in range(1, 4):
            increments = [run*c for c in coeff]
            limit = 1 << (max(increments).bit_length()+1)
            masks = {0}
            for delta in increments:
                variants = {x ^ (x+delta) for x in range(limit)}
                masks = {a ^ b for a in masks for b in variants}
            assert (0 in masks) == predicted_neutral

    for coeff in [(1,1), (1,1,1), (2,2,4), (2,4,4)]:
        @cache
        def game(passive, active):
            options = {game(passive-k,tuple(a+k*c for a,c in zip(active,coeff)))
                       for k in range(1,passive+1)}
            for i, amount in enumerate(active):
                for new in range(amount):
                    options.add(game(passive,active[:i]+(new,)+active[i+1:]))
            return mex(options)
        if coeff == (1,1):
            assert game(1,(0,0)) == 1
        least = min(c & -c for c in coeff)
        if sum((c & -c) == least for c in coeff) % 2:
            for active in product(range(3),repeat=len(coeff)):
                assert game(2,active) == reduce(xor,active,0)
    print("Verified the least-valuation carry test for 511 feed vectors and three run lengths.")


if __name__ == "__main__":
    check_fraction_heaps()
    check_carry_packets()
    check_priority()
    check_signed_cycles()
    check_cube(8)
    check_cyclic(2, range(1, 16))
    check_cyclic(8, [1])
