"""Exact finite controls, hostile prefix witnesses, and consecutive-prime instances."""
from itertools import product
from math import isqrt


def difference(row):
    return [abs(y - x) for x, y in zip(row, row[1:])]


def apex(row):
    while len(row) > 1:
        row = difference(row)
    return row[0]


def hostile(free, tail):
    """Return two admissible prefixes with apices 0 and 2, or None if they cannot exist."""
    if not any(tail):
        return [0] * free, [2] + [0] * (free - 1)
    first_one = tail.index(1)
    row, a = tail[:], 0
    while any(row):
        a += 1
        row = difference(row)
    if a > free + first_one:
        return None
    parity = tail[:]
    for _ in range(free):
        parity.insert(0, sum(parity[j - 1] for j in range(1, a + 1)
                            if j & a == j) % 2)
    prefix = [3 * v if i < a else v for i, v in enumerate(parity[:free])]
    other = prefix[:]
    other[0] = 2 if prefix[0] == 0 else 1
    return prefix, other


def test_folds():
    cases = 0
    for free in range(1, 5):
        for fixed in range(8):
            for bits in product((0, 1), repeat=fixed):
                tail = list(bits)
                witness = hostile(free, tail)
                has_hot = any(apex(list(x) + tail) > 1
                              for x in product(range(4), repeat=free))
                assert has_hot == (witness is not None)
                if witness:
                    assert {apex(x + tail) for x in witness} == {0, 2}
                cases += 1
    return cases


def test_drives(free):
    # Full integer states are indexed by packed two-bit cells, leftmost least significant.
    size = 4 ** free
    images = [[0] * size for _ in range(2)]
    safe_suffix = [0] * size
    for state in range(size):
        row = [(state >> (2 * i)) & 3 for i in range(free)]
        safe_suffix[state] = next((j for j, x in enumerate(reversed(row)) if x > 1), free)
        for bit in (0, 1):
            new = difference(row + [bit])
            images[bit][state] = sum(x << (2 * i) for i, x in enumerate(new))
    initial_bad = {s for s in range(size) if safe_suffix[s] < free}

    def visit(bad, ones, t):
        predicted = min(free, max((min(j - ones[0], t - j) for j in ones), default=0))
        assert min((safe_suffix[s] for s in bad), default=free) == predicted
        if t == 2 * free + 3:
            return 1
        count = 1
        for bit in (0, 1):
            next_bad = {images[bit][s] for s in bad} & initial_bad
            count += visit(next_bad, ones + [t] if bit else ones, t + 1)
        return count

    return visit(initial_bad, [], 0)


def collatz_word(n, ticks):
    bits = []
    for _ in range(ticks):
        bits.append(n & 1)
        n = (3 * n + 1) // 2 if n & 1 else n // 2
    return bits


def clock(bits, width):
    first = bits.index(1)
    return width + bits.index(1, first + width)


def clock_tests():
    for n in range(1, 257):
        bits = collatz_word(n, 96)
        first = bits.index(1)
        assert first == (n & -n).bit_length() - 1
        for width in range(1, 33):
            assert (clock(bits, width) == 2 * width + first) == bool(bits[first + width])
    u, v = collatz_word(11, 96), collatz_word(1, 96)
    assert max(f for f in range(1, 90) if clock(u, f) != clock(v, f)) == 8
    for width in range(1, 5):
        horizon = width + 8
        counts = [0] * 7
        for n in range(1 << horizon):
            bits = collatz_word(n, horizon)
            try:
                excess = clock(bits, width) - 2 * width
            except ValueError:
                continue
            if excess < len(counts):
                counts[excess] += 1
        assert counts == [(m + 1) * (1 << (horizon - m - 2)) for m in range(7)]


def prime_observations():
    # The upper bound supplies more than the 800 odd-prime gaps needed below.
    limit = 10000
    prime = bytearray([1]) * limit
    prime[:2] = bytes(2)
    for p in range(2, isqrt(limit - 1) + 1):
        if prime[p]:
            prime[p*p::p] = bytes(len(prime[p*p::p]))
    odd = [n for n in range(3, limit) if prime[n]]
    row = [d // 2 for d in difference(odd)]
    rows = [row[:800]]
    for _ in range(524):
        rows.append(difference(rows[-1]))
    cases = [(3, 0, 8, 1), (5, 0, 12, 1), (11, 0, 22, 2),
             (16, 1, 32, 3), (32, 8, 66, 1), (64, 9, 128, 1),
             (128, 8, 258, 6), (256, 12, 512, 7)]
    for free, cut, universal, actual in cases:
        assert 2 <= max(rows[cut][:free]) <= 3
        drive = [r[free] for r in rows[cut:cut + universal]]
        assert max(drive) == 1
        first = drive.index(1)
        last = drive.index(1, first + free)
        assert last + free == universal
        assert next(i for i in range(universal + 1)
                    if max(rows[cut + i][:free]) < 2) == actual
        print(f'prime strip F={free}, cut={cut}: universal={universal}, actual={actual}')


if __name__ == '__main__':
    print('hostile-tail tests:', test_folds())
    print('complete width-control-prefix tests:', sum(test_drives(f) for f in range(1, 7)))
    clock_tests()
    prime_observations()
