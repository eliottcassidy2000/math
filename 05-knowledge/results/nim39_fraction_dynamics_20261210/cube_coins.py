"""Exact finite checks for the four-coin, incidence and parity-code theorems."""

from collections import Counter
from functools import cache, reduce
from itertools import combinations
from operator import xor


def nim(points):
    return reduce(xor, points, 0)


@cache
def welter_mex(points):
    options = set()
    for x in points:
        for y in range(x):
            if y not in points:
                child = tuple(sorted((set(points) - {x}) | {y}))
                options.add(welter_mex(child))
    value = 0
    while value in options:
        value += 1
    return value


def welter_pair_mask(points):
    differences = (y - x for x, y in combinations(sorted(points), 2))
    return nim(points) ^ nim(2 * (delta & -delta) - 1 for delta in differences)


def four_coin_value(points):
    modulus = 2 * max((y - x) & (x - y) for x, y in combinations(sorted(points), 2))
    s = nim(points)
    return (s & -modulus) | (-s % modulus)


def binary_rank(vectors):
    basis = {}
    for v in vectors:
        while v:
            pivot = v.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = v
                break
            v ^= basis[pivot]
    return len(basis)


def gram(points):
    evaluations = [1 | (x << 1) for x in points]
    return tuple(nim(e for e in evaluations if e & (1 << j)) for j in range(4))


def automaton_rank(points):
    return binary_rank(sum(1 << (x ^ y) for x in points) for y in range(8))


def parity_code(number, h, a, c):
    code = 0
    for j in range(h):
        digit = number & 1
        code |= digit << j
        number //= 2
        if digit:
            number = a * number + c
    return code


def check_masks():
    outputs = Counter()
    values = Counter()
    switches = Counter()
    for mask in range(256):
        points = tuple(x for x in range(8) if mask & (1 << x))
        matrix = gram(points)
        outputs[matrix] += 1
        assert (binary_rank(matrix) == 4) == (len(points) == 4 and nim(points) != 0)
        if len(points) != 4:
            continue
        s = nim(points)
        g = welter_mex(points)
        assert g == -s % 8 == four_coin_value(points)
        assert automaton_rank(points) == binary_rank(matrix) == (4 if s else 2)
        if s:
            assert {x ^ s for x in points} == set(range(8)) - set(points)
        values[g] += 1
        image = [parity_code(x, 3, 3, 2) for x in points]
        switches[bool(s), bool(nim(image))] += 1
    assert len(outputs) == 128 and set(outputs.values()) == {2}
    assert values == {0: 14, **dict.fromkeys(range(1, 8), 8)}
    assert switches == {(False, False): 6, (False, True): 8,
                        (True, False): 8, (True, True): 48}
    print("All 256 masks; 128 Gram matrices; four-coin value census", sorted(values.items()))


def check_codes():
    parameters = 0
    for h in range(2, 6):
        size = 1 << h
        half = size // 2
        for a in range(1, half, 2):
            for c in range(half):
                images = [parity_code(x, h, a, c) for x in range(size)]
                assert len(set(images)) == size
                actual = all(images[x ^ y] == images[x] ^ images[y]
                             for x in range(size) for y in range(size))
                predicted = any((a - sign) % half == 0
                                and (c - (sign - 1) // 2) % (half // 2) == 0
                                for sign in (1, -1))
                assert actual == predicted
                parameters += 1
    print("All", parameters, "parameter residues at depths two through five")


if __name__ == "__main__":
    check_masks()
    check_codes()
    for points in combinations(range(16), 4):
        assert welter_mex(points) == four_coin_value(points) == welter_pair_mask(points)
    assert welter_pair_mask([0, 1, 2, 3, 4, 8, 16, 28]) == 16
    print("Direct legal-move mex on all 1,820 four-coin subsets of sixteen addresses")
