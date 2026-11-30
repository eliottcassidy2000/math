"""Replay the three-digit flip chart, its inherited repairs, and the sevenfold carry."""
from math import isqrt
from itertools import combinations, permutations, product

EDGES = tuple(combinations(range(7), 2))
BASE = 278
SWITCH = (1310740, 4099, 33536)
RELABEL = (5, 6, 3, 2, 4, 1, 0)  # Original 0..5 and terminal w.
SEED = [(j, i) if i == 0 and j in (4, 5) else (i, j)
        for i, j in combinations(range(6), 2)] + [(4, 6), (6, 2)]


def board(d):
    mask = BASE
    for i, switches in enumerate(SWITCH):
        if d & (1 << i):
            mask ^= switches
    return mask


def verify_chart():
    assert all(x & y == 0 for x, y in combinations(SWITCH, 2))
    arcs = {}
    for d in range(8):
        edges = {((a, b) if board(d) & (1 << i) else (b, a))
                 for i, (a, b) in enumerate(EDGES)}
        paths = {p for p in permutations(range(7))
                 if all(pair in edges for pair in zip(p, p[1:]))}
        closing = sum((p[-1], p[0]) in edges for p in paths)
        assert (len(paths), closing) == (25 + 2*d, 7*(d % 2))
        arcs[d] = paths
        losses = sum((RELABEL[a], RELABEL[b]) not in edges for a, b in SEED)
        assert losses + d.bit_count() == (6 if d < 4 else 4)
    assert not set.intersection(*arcs.values())
    for d, b in product(range(4), range(2)):
        child = 2*d + b
        changed = board(d) ^ board(child)
        assert changed.bit_count() <= 10
        assert len(arcs[child]) == 2*len(arcs[d]) - 25 + 2*b


def step(carry, bit):
    return divmod(carry + 7*bit, 2)


def verify_carry():
    seen, layer = set(), {75}
    for _ in range(8):
        seen |= layer
        layer = {step(c, b)[0] for c in layer for b in (0, 1)}
    assert layer == set(range(8))
    assert seen == set(range(16)) | {18, 20, 22, 24, 37, 41, 75}
    for d in range(4096):
        c, result = 75, 0
        for i in range(d.bit_length()):
            c, out = step(c, (d >> i) & 1)
            result |= out << i
        assert result + (c << d.bit_length()) == 7*d + 75


if __name__ == '__main__':
    verify_chart()
    verify_carry()
    for a, k, expected in [(27, 30, 36507222043), (25, 40, 37383395344409)]:
        prime = a + (34 << k)
        assert prime == expected and all(prime % n for n in range(3, isqrt(prime)+1, 2))
    expected_pairs = [(27, 30, 255550554301), (25, 40, 261683767410863)]
    assert all(7 * (a + (34 << k)) == q for a, k, q in expected_pairs)
    print("Eight chart corners and their binary moves verified; 23 sevenfold carries.")
