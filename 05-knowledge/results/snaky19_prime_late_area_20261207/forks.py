"""Exact marked Snaky and Collatz affine products modulo 19."""
from collections import Counter
from math import comb

P = 19
IDENTITY = (1, 0, 1, 0)
TURN = ((8, 11, 2, 0), (12, 7, 7, 6))


def compose(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e % P, (a*f+b) % P, c*g % P, (c*h+d) % P


def inverse(state):
    a, b, c, d = state
    e, g = pow(a, -1, P), pow(c, -1, P)
    return e, -e*b % P, g, -g*d % P


def check_layers():
    log_geometry = {pow(8, j, P): j for j in range(6)}
    log_arithmetic = {pow(2, j, P): j for j in range(18)}
    layer = {IDENTITY}
    sizes = []
    for depth in range(26):
        assert all((2*log_arithmetic[c]-log_geometry[a]-depth) % 6 == 0
                   for a, b, c, d in layer)
        sizes.append(len(layer))
        if depth < 25:
            layer = {compose(state, turn) for state in layer for turn in TURN}
    assert len(layer) == 6498
    assert sizes[-2] == 6481
    return sizes


def check_block_counts():
    block10 = compose(TURN[1], TURN[0])
    block01 = compose(TURN[0], TURN[1])
    assert block10 == (1, 6, 14, 6)
    assert block01 == (1, 10, 14, 12)
    assert compose(block01, inverse(block10)) == (1, 4, 1, 6)
    layers = {(0, IDENTITY): 1}
    for _ in range(18):
        more = Counter()
        for (swaps, state), count in layers.items():
            more[swaps, compose(state, block10)] += count
            more[swaps+1, compose(state, block01)] += count
        layers = more
    for swaps in range(19):
        total = comb(18, swaps)
        for y in range(19):
            state = (1, (13+4*swaps) % P, 1, y)
            correction = (-1)**swaps * (18 if y == 0 else -1)
            assert 19*layers.get((swaps, state), 0) == total + correction
    return [layers[11, (1, 0, 1, y)] for y in range(19)]


if __name__ == "__main__":
    print("Exact depth sizes:", check_layers())
    print("Closed-pose balanced block counts by inverse translation:", check_block_counts())
