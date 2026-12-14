"""Reproduce the finite checks of GILBREATH-DYNAMIC-BREAKS.md (standard library)."""

from itertools import groupby, product
from math import gcd
from random import Random


def diff(row):
    return [abs(a - b) for a, b in zip(row, row[1:])]


def strips(row, h):
    pos = 0
    for binary, group in groupby(row, lambda x: x in (0, h)):
        v = list(group)
        if binary and h in v:
            yield pos, v
        pos += len(v)


def winner(pulses, depth):
    """Right parent is 1, left parent 0. Lucas XOR computed directly."""
    def parity(d, x):
        return sum((s - x) & ~d == 0 for s in pulses) % 2

    x = 0
    path = []
    assert parity(depth, x)
    for d in reversed(range(depth)):
        bit = 1 - parity(d, x)
        path.append(bit)
        x += bit
        assert parity(d, x)
    return path


def run_count(path):
    return sum(1 for _ in groupby(path))


def check_binary():
    total = 0
    for d in range(1, 65):
        for a in range(d + 1):
            for b in range(a, d + 1):
                positions = set((a, b))
                if sum(i & ~d == 0 for i in positions) % 2 == 0:
                    continue
                path = winner(positions, d)
                assert run_count(path) <= sum(
                    j + 1 for j in range(d.bit_length()) if d >> j & 1
                )
                if a == b:
                    assert run_count(path) <= d.bit_count()
                elif (b - a) & (b - a - 1) == 0:
                    assert run_count(path) <= (d + b - a).bit_count()
                total += 1
    print("one- or two-mark cuts with odd apex", total)


def check_transitions():
    total = linked = 0
    for n in range(2, 9):
        for tape in product(range(4), repeat=n):
            row = list(tape)
            age = 1
            while len(row) > 1:
                h = max(row)
                nxt = diff(row)
                k = max(nxt)
                if h == k:
                    age += 1
                else:
                    total += 1
                    last = -1
                    for j, u in enumerate(row):
                        if u == h:
                            assert last < 0 or j == last + 1 or j > last + age
                            last = j
                    if h < 2 * k:
                        for i, v in strips(nxt, k):
                            src = row[i:i + len(v) + 1]
                            if h in src:
                                linked += 1
                                assert set(src) == {h, h - k}
                                marks = [j for j, x in enumerate(v) if x]
                                assert all(b - a > age for a, b in zip(marks, marks[2:]))
                    age = 1
                row = nxt
    print("drops", total, "linked strips at h < 2k", linked)


def check_marked():
    total = 0
    for n in (2, 4, 8, 16, 32):
        for a in range(n):
            for b in range(a + 1, n):
                for h in range(1, 8):
                    row = [0] * n
                    row[a], row[b] = h, h - 1
                    while len(row) > 1:
                        row = diff(row)
                    assert row == [1]
                    total += 1
    print("consecutive marked heights", total)


def sharp_word(n, h):
    """An integer tape with one drop h -> h-1 and a long two-mark route."""
    x = [None, 0]
    for j in range(1, n):
        x.append(x[-1] + (2 ** (j + 1) + (-1) ** j) // 3)
    d = 2**n - 2
    a, b = x[-2:]
    path = winner((a, b), d)
    assert run_count(path) - 1 == 2 + sum(2 * (j // 2) for j in range(2, n))
    # The old plateau lasts tau = d + 2. Its terminal row has width d + 2.
    tau = d + 2
    tape = [0] * (2 * tau - 1)
    tape[tau - 1] = h
    tape[a] = tape[tau + b] = h - 1
    row = tape
    for _ in range(tau - 1):
        row = diff(row)
    assert row == [1] * (a + 1) + [h] * (b - a) + [1] * (d + 1 - b)
    row = diff(row)
    assert [j for j, v in enumerate(row) if v] == [a, b]
    for _ in range(d):
        row = diff(row)
    assert row == [h - 1]
    return len(tape), run_count(path) - 1


def wheel_tape(W, T, C, F):
    """Return spike first. C and F encode the block and within-block phases."""
    B = len(C) - 1
    assert T == 8 * len(F) and T & (T - 1) == 0 and C[0] == F[0] == 0
    E = W * ((3 * B + W - 1) // W)
    signed = []
    for i in range(0, B * T + 1, 8):
        phase = C[i // T] ^ F[(i % T) // 8]
        assert len(signed) == i
        sign = 1 - 2 * phase
        if i and signed[-1] == sign:
            signed[-2:] = [-sign * k for k in (1, 3, 3, 5, 3, 1)]
        signed.extend([sign, -sign] * (((8 if i < B * T else 4) + i - len(signed)) // 2))
    u = [(W + k) // 2 for k in signed]
    for i, v in enumerate(u):
        phase = C[i // T] ^ F[(i % T) // 8]
        assert (v - (W + 1) // 2 - i) % 2 == phase
    return [E] + u


def check_wheel():
    W, T, B = 3 * 5 * 7, 64, 128
    rng = Random(313)
    C = [0] + [rng.getrandbits(1) for _ in range(B)]
    F = [0] + [rng.getrandbits(1) for _ in range(T // 8 - 1)]
    tape = wheel_tape(W, T, C, F)
    N = len(tape)
    assert N == B * T + 5
    s = 0
    residues = {0}
    for gap in tape:
        s = (s + 2 * gap) % W
        residues.add(s)
    assert residues <= {0, 1, 4, 7, 9, 12, 15, 16}
    for p in (3, 5, 7):
        assert len({r % p for r in residues}) < p
    # Integer as a bitset, with the first bulk bit in the low position.
    bits = sum((v % 2) << i for i, v in enumerate(tape[1:]))
    lowest = min((((bits ^ (bits >> p)) & ((1 << (N - 1 - p)) - 1)).bit_count(), p)
                 for p in range(1, N // 2 + 1))
    row = diff(tape)
    assert max(row[1:]) == 1
    apex = row[0]
    sibling_bits = sum(v << i for i, v in enumerate(row[1:]))
    payments = [None]
    for t in range(1, N - 1):
        loss = sibling_bits & 1
        payments.append(loss)
        if t > T:
            if t % T == 0:
                j = t // T
                assert loss == sum(C[i] ^ C[i - 1] for i in range(1, j + 1)
                                   if (i - 1) & ~(j - 1) == 0) % 2
            else:
                assert loss == 0
        apex -= loss
        sibling_bits = (sibling_bits ^ (sibling_bits >> 1)) & ((1 << (N - t - 2)) - 1)
    assert apex >= 3
    starts = [1] + [t + 1 for t in range(1, N - 1) if payments[t]] + [N]
    print("wheel N", N, "min (mismatches, shift)", lowest,
          "apex", apex, "longest plateau", max(y - x for x, y in zip(starts, starts[1:])))
    # The shallow gcd calculation on this sample uses a fixed width 256.
    row = tape
    for _ in range(T // 2):
        for i in range(0, len(row) - 127, 128):
            assert gcd(*row[i:i + 128]) == 1
        row = diff(row)


if __name__ == "__main__":
    check_transitions()
    check_binary()
    check_marked()
    for h in (3, 4, 7):
        print(h, "(tape width, turns)", [sharp_word(n, h) for n in range(3, 10)])
    check_wheel()
