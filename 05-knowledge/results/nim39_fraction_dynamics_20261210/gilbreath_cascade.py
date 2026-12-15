"""Finite computations for GILBREATH-CASCADE.md. Run with python3 -B and NumPy."""

from fractions import Fraction
from itertools import product
from math import gcd, log

import numpy as np

from gilbreath_dynamic_breaks import wheel_tape
from gilbreath_maximum_cuts import initial_gaps


def test_row(values, depth, a, b, threshold):
    cap = max(values)
    for i, first in enumerate(values):
        if not first:
            continue
        q = 0
        for j in range(i + 1, len(values)):
            if not values[j]:
                break
            q = gcd(q, values[j] - first)
            if not q:
                continue
            if q < threshold:
                break
            age = j - i
            x = age
            bit = 0
            while x:
                bit ^= (values[i + x] - first) // q & 1
                x = (x - 1) & age
            if not bit:
                continue
            if cap < 2 * q:
                m = min(values[i:j + 1])
                assert 0 < m < q
                a = max(a, (Fraction(age * (m + q), m), depth, i, age, m, q))
            else:
                b = max(b, (age, depth, i, q))
    return a, b


def scan(gaps, threshold=3):
    initial = max(gaps)
    row = gaps
    a, b = (Fraction(0),), (0,)
    ages = {}
    depth = 0
    while len(row) and max(row) >= threshold:
        rowlist = row.tolist() if isinstance(row, np.ndarray) else row
        a, b = test_row(rowlist, depth, a, b, threshold)
        H = threshold
        while 2 * H <= max(rowlist):
            H *= 2
        ages[H] = ages.get(H, 0) + 1
        if isinstance(row, np.ndarray):
            row = np.abs(np.diff(row))
        else:
            row = [abs(x - y) for x, y in zip(row, row[1:])]
        depth += 1
    for H, time in ages.items():
        assert H <= initial
        # An exact rational upper bound for the logarithm is not needed.
        assert time <= max(1, a[0] / 2, b[0]) + a[0] * log(2)
    return depth, a, b, sorted(ages.items(), reverse=True)


def thue_morse_checks():
    for exponent in range(2, 13):
        m = 1 << exponent
        word = sum((i.bit_count() & 1) << i for i in range(m))
        both = word | (word << m)
        for lag in range(1, m):
            if lag != m // 2:
                errors = ((word ^ (both >> lag)) & ((1 << m) - 1)).bit_count()
                assert m // 4 <= errors <= 3 * m // 4


def model(u, W):
    T = 1 << u
    D = 16 * u
    E = W * ((3 * D + W - 1) // W)
    initial = E - (W + 1) // 2
    peak = initial - (u - 2)
    assert peak >= 4 and W >= 7 and W % 2
    # C_j is the XOR of all prescribed Newton coefficients at submasks of j.
    taps = set()
    J = 1
    for h in range(peak, 2, -1):
        J += (D + h - 1) // h
        if h > 3:
            taps.add(J)
    C = [sum((j & ~i) == 0 for j in taps) & 1 for i in range(J + 1)]
    F = [i.bit_count() & 1 for i in range(T // 8)]
    tape = wheel_tape(W, T, C, F)
    # The earlier wheel example chose a different spike, also 0 modulo W.
    tape[0] = E
    n = len(tape)
    assert n == J * T + 5 and tape[0] == E
    total = 0
    for x in tape:
        total += 2 * x
        assert total % W in {0, 1, 4, 7, 9, 12, 15, 16}
    # All bulk differences are at most one. Row zero contributes only the
    # spike-neighbor pair. At later rows the positive interval extends exactly
    # through the first run of ones. Its full-length Pascal read is nonzero.
    row = [abs(x - y) for x, y in zip(tape, tape[1:])]
    assert row[0] == initial and row[1] == 1 and max(row[1:]) == 1
    assert E < 2 * initial
    score = Fraction(E, tape[1])
    h = initial
    bulk = int("".join(map(str, reversed(row[1:]))), 2)
    for t in range(1, n - 1):
        expected = (t == 1 or t in (1 << j for j in range(3, u))
                    or t % T == 0 and t // T in taps)
        assert (bulk & 1) == expected
        if h >= 4 and expected:
            first_zero = ((bulk + 1) & -(bulk + 1)).bit_length() - 1
            score = max(score, h * first_zero)
        h -= int(expected)
        bulk = (bulk ^ (bulk >> 1)) & ((1 << (n - t - 2)) - 1)
    assert h == 3
    bits = int("".join(str(x & 1) for x in reversed(tape[1:])), 2)
    least = min((((bits ^ (bits >> p)) & ((1 << (n - 1 - p)) - 1)).bit_count(), p)
                for p in range(1, T // 16 + 1))
    print("wheel", (u, T, D, n, E, score, h, least), flush=True)


if __name__ == "__main__":
    words = 0
    for n in range(1, 7):
        for tape in product(range(1, 7), repeat=n):
            for cutoff in (2, 3):
                scan(tape, cutoff)
            words += 1
    print("positive tapes", words, flush=True)
    thue_morse_checks()
    for u in (6, 7):
        model(u, 15)
    for n in (256, 1024, 4096, 16384, 65536):
        print("primes", n, scan(initial_gaps(n)), flush=True)
