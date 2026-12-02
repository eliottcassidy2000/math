"""Construct strong tournament pairs differing at one arc with a prescribed endpoint-product loss."""
from itertools import combinations
from math import isqrt
import sys

from one_arc_check import path_counts, profiles, right_state, tournament


def digit_control(k):
    """Return (C, r, t, z) with start counts k and 2k at r,t; z has one predecessor."""
    if k < 1:
        raise ValueError("the half-factor must be positive")
    length = k.bit_length()
    g, z, w, r, t = range(length, length + 5)
    rows = [0] * (length + 5)

    def arc(i, j):
        rows[i] |= 1 << j

    for i, j in combinations(range(g + 1), 2):
        arc(i, j)
    arc(g, z)
    arc(g, w)
    arc(z, w)
    for j in range(length):
        arc(z, j)
        if k & (1 << (length - 1 - j)):
            arc(w, j)
        else:
            arc(j, w)
    arc(t, r)
    arc(t, w)
    arc(r, w)
    for v in range(w):
        arc(v, r)
        arc(v, t)
    return tuple(rows), r, t, z


def insert_at_gate(C, z, B, b):
    """Retain C and B disjointly. Every cross arc points into C except z -> b."""
    n = len(C)
    c_mask = (1 << n) - 1
    rows = list(C) + [(row << n) | c_mask for row in B]
    rows[z] |= 1 << (n + b)
    rows[n + b] ^= 1 << z
    return tuple(rows)


def switch_pair(k, B, b, kernel_order=5):
    """Literal boards on the same labels. For d=2k they lose d*S_b(B) paths."""
    C, r, _, z = digit_control(k)
    W = insert_at_gate(C, z, B, b)
    if kernel_order == 5:
        p, masks = 4, (8, 10)
    elif kernel_order == 6:
        p, masks = 0, (286, 414)
    else:
        raise ValueError("kernel order must be five or six")
    outputs = []
    for mask in masks:
        K = tournament(kernel_order, mask)
        all_W = ((1 << len(W)) - 1) << kernel_order
        rows = [row | all_W for row in K] + [row << kernel_order for row in W]
        rows[p] ^= 1 << (kernel_order + r)
        rows[kernel_order + r] ^= 1 << p
        outputs.append(tuple(rows))
    return tuple(outputs)


def starts(rows):
    full = (1 << len(rows)) - 1
    converse = tuple(full ^ (1 << i) ^ row for i, row in enumerate(rows))
    return path_counts(converse)[1][-1]


def validate(rows):
    assert all(not (row >> i & 1) for i, row in enumerate(rows))
    assert all(((rows[i] >> j) ^ (rows[j] >> i)) & 1 for i, j in combinations(range(len(rows)), 2))


def strong(rows):
    for graph in (rows, tuple(sum(1 << i for i, row in enumerate(rows) if row >> j & 1)
                              for j in range(len(rows)))):
        seen, prev = 1, 0
        while prev != seen:
            prev = seen
            for i, row in enumerate(graph):
                if prev >> i & 1:
                    seen |= row
        if seen.bit_count() != len(rows):
            return False
    return True


def prime_witness():
    B, b, k = (6, 4, 8, 3), 0, 30
    C, r, t, z = digit_control(k)
    W = insert_at_gate(C, z, B, b)
    h, response, s, _ = right_state(W, r)
    assert (h, response, s) == (22423, 828000, 60)
    high, low = (23*h + 24*response - e*s for e in (8, 10))
    assert high - low == starts(C)[t] * starts(B)[b] == 120
    assert (high, low) == (20387249, 20387129)
    assert low == 7*2912447
    for candidate in (high, low//7):
        assert all(candidate % divisor for divisor in range(2, isqrt(candidate) + 1))
    boards = switch_pair(k, B, b, kernel_order=6)
    for T in boards:
        validate(T)
        assert strong(T)
    return boards


def verify():
    for k in range(1, 33):
        C, r, t, _ = digit_control(k)
        validate(C)
        s = starts(C)
        assert strong(C) and (s[r], s[t]) == (k, 2*k)
    trials = 0
    for n in range(1, 4):
        for mask in range(1 << (n*(n-1)//2)):
            B = tournament(n, mask)
            for b, s in enumerate(starts(B)):
                for k in (1, 2, 3):
                    C, r, _, z = digit_control(k)
                    W = insert_at_gate(C, z, B, b)
                    validate(W)
                    assert starts(W)[r] == k*s
                    assert not s or strong(W)
                    trials += 1
    print(f'32 literal even-factor controls and {trials} marked gate products passed')

    # Different bits in the control and two compatible starts in a strong right input.
    B, b, k = (6, 12, 8, 1), 1, 3
    T0, T1 = switch_pair(k, B, b)
    assert strong(B) and starts(B)[b] == 2
    for T in (T0, T1):
        validate(T)
        assert strong(T)
    diffs = {(i, j) for i, j in combinations(range(len(T0)), 2) if (T0[i] ^ T1[i]) >> j & 1}
    assert diffs == {(0, 2)}
    h = [path_counts(T)[0][-1] for T in (T0, T1)]
    C, r, t, z = digit_control(k)
    W = insert_at_gate(C, z, B, b)
    base, response, sw, _ = right_state(W, r)
    assert h == [9*(base+response)-sw, 9*(base+response)-3*sw]
    assert h[0]-h[1] == starts(C)[t]*starts(B)[b] == 12
    print(f'{len(T0)} vertices, one arc 0->2: {h[0]} -> {h[1]}, loss 6*2')
    print('W ordinary height, return response, marked starts:', base, response, sw)
    for mask, expected_end in [(286, 8), (414, 10)]:
        K = tournament(6, mask)
        assert strong(K) and profiles(K)[0][:3] == (23, 24, expected_end)
    prime_witness()
    print('20-site example: 20387249 (prime) -> 20387129 (7 * 2912447 prime), loss 60*2')


if __name__ == '__main__':
    if sys.argv[1:] == ['--prime-witness']:
        for rows in prime_witness():
            print(*rows)
    else:
        verify()
