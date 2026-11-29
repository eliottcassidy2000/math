"""Orbit fills, ordered path covers, and the two sevenfold tournament actions."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, gcd


def circulant(n, steps):
    return tuple(sum(1 << ((i + s) % n) for s in steps) for i in range(n))


def height(rows):
    n = len(rows)
    full = (1 << n) - 1

    @cache
    def visit(remaining, last):
        if remaining == 0:
            return 1
        options = rows[last] & remaining
        total = 0
        while options:
            bit = options & -options
            total += visit(remaining ^ bit, bit.bit_length() - 1)
            options ^= bit
        return total

    return sum(visit(full ^ (1 << i), i) for i in range(n))


def covers(rows):
    n = len(rows)
    descents = Counter(sum(not (rows[a] & (1 << b)) for a, b in zip(path, path[1:]))
                       for path in permutations(range(n)))
    return tuple(sum(count * comb(n - 1 - d, k - 1 - d)
                     for d, count in descents.items() if d < k) for k in range(1, n + 1))


def flags(rows):
    """Flag is a maximal ordered path up to a permutation preserving all arcs."""
    n = len(rows)
    signatures = set()
    for path in permutations(range(n)):
        if all(rows[a] & (1 << b) for a, b in zip(path, path[1:])):
            signatures.add(tuple(int(bool(rows[path[a]] & (1 << path[b])))
                                 for a in range(n) for b in range(a + 2, n)))
    pairs = [(a, b) for a in range(n) for b in range(a + 2, n)]
    reverse = [pairs.index((n - 1 - b, n - 1 - a)) for a, b in pairs]
    fixed = sum(sig == tuple(sig[j] for j in reverse) for sig in signatures)
    return len(signatures), fixed


def spectrum_controls(n, generator):
    # Compare the signed compatibility polynomial with all invariant orientations.
    identity = tuple(range(n))
    group = [identity]
    g = generator
    while g != identity:
        group.append(g)
        g = tuple(generator[i] for i in g)
    bits = {}
    for a, b in combinations(range(n), 2):
        if (a, b) in bits:
            continue
        i = len(set(j for j, _ in bits.values()))
        for g in group:
            assert (g[b], g[a]) not in bits
            bits[g[a], g[b]] = (i, 1)
        for g in group:
            bits[g[b], g[a]] = (i, 0)
    d = len(set(i for i, _ in bits.values()))
    seen, patterns = set(), []
    for path in permutations(range(n)):
        if path in seen:
            continue
        seen.update(tuple(g[a] for a in path) for g in group)
        one = zero = 0
        for a, b in zip(path, path[1:]):
            i, wanted = bits[a, b]
            if wanted:
                one |= 1 << i
            else:
                zero |= 1 << i
        if not (one & zero):
            patterns.append((one, zero))
    polynomial = Counter()

    def collect(index, one, zero, size):
        count = 1 << (d - (one | zero).bit_count())
        for j in range(size + 1):
            polynomial[j] += count * comb(size, j) * (-1)**(size - j)
        for i in range(index, len(patterns)):
            a, b = patterns[i]
            if not (one & b or zero & a):
                collect(i + 1, one | a, zero | b, size + 1)

    collect(0, 0, 0, 0)
    direct = Counter()
    for word in range(1 << d):
        rows = [0] * n
        for (a, b), (i, wanted) in bits.items():
            if (word >> i) & 1 == wanted:
                rows[a] |= 1 << b
        h = height(tuple(rows))
        assert h % len(group) == 0
        direct[h // len(group)] += 1
    assert +polynomial == direct and not any(k < 0 for k in polynomial.values())
    return sorted(direct.items())


def main():
    upper = 2**60 * (2**61 - 1) + 1
    assert 3**76 <= upper < 3**77 and gcd(upper, factorial(532)) == 1
    for p in (3, 5, 7, 11):
        counts = Counter()
        for signs in product((1, -1), repeat=(p - 1) // 2):
            steps = [(i + 1) * sign for i, sign in enumerate(signs)]
            counts[height(circulant(p, steps))] += 1
        print("prime", p, "heights and halfsets", sorted(counts.items()))
    a, b = (circulant(7, steps) for steps in ((1, 2, 3), (1, 2, 4)))
    assert covers(circulant(5, (1, 2))) == (15, 90, 210, 240, 120)
    common = (1638, 6678, 15120, 20160, 15120, 5040)
    assert covers(a) == (175,) + common and covers(b) == (189,) + common
    assert flags(a) == (25, 9) and flags(b) == (9, 3)
    print("carousel and Paley flags", flags(a), flags(b))
    steps = []
    for mask in range(128):
        rows = list(a)
        for i in range(7):
            if mask & (1 << i):
                j = (i + 3) % 7
                rows[i] ^= 1 << j
                rows[j] ^= 1 << i
        steps.append(height(tuple(rows)))
    assert {steps[1 << i] for i in range(7)} == {151}
    assert {steps[127 ^ (1 << i)] for i in range(7)} == {159}
    for n, generator in ((4, (0, 1, 2, 3)), (5, (1, 2, 0, 3, 4)), (5, (1, 2, 3, 4, 0))):
        print("orbit polynomial", n, generator, spectrum_controls(n, generator))


if __name__ == "__main__":
    main()
