"""Exact checks for the signed eight-axis action and the extended Hamming code."""
from collections import Counter
from functools import reduce
from itertools import combinations, product
from operator import xor


def multiply(g, h):
    i, j = g
    k, l = h
    return (i + (-1)**j * k + 4*j*l) % 8, (j+l) % 2


group = list(product(range(8), range(2)))
axes = list(product(range(4), range(2)))


def action(g, root):
    out = [0]*8
    for axis, coordinate in zip(axes, root):
        power, parity = multiply(g, axis)
        dest = axes.index((power % 4, parity))
        out[dest] = coordinate if power < 4 else -coordinate
    return tuple(out)


def orbits(roots):
    pending = roots.copy()
    count = 0
    while pending:
        root = next(iter(pending))
        orbit = {action(g, root) for g in group}
        assert len(orbit) == 16 and orbit <= pending
        pending -= orbit
        count += 1
    return count


def check():
    integer = set()
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            v = [0]*8
            v[i], v[j] = a, b
            integer.add(tuple(v))
    half = {v for v in product((-1, 1), repeat=8) if v.count(-1) % 2 == 0}
    assert (len(integer), len(half)) == (112, 128)
    assert (orbits(integer), orbits(half)) == (7, 8)
    syndrome = Counter()
    code_weights = Counter()
    for root in half:
        minus = [i for i in range(8) if root[i] == -1]
        label = reduce(xor, minus, 0)
        syndrome[label] += 1
        if label == 0:
            code_weights[len(minus)] += 1
    assert syndrome == Counter({k: 16 for k in range(8)})
    assert code_weights == {0: 1, 4: 14, 8: 1}
    assert sum(code_weights.values())-1 == 15
    assert len(half)-15 == 113
    integer_labels = Counter()
    for root in integer:
        i, j = [i for i, x in enumerate(root) if x]
        integer_labels[i ^ j] += 1
    assert integer_labels == Counter({k: 16 for k in range(1, 8)})
    print("E8 root orbits: 7 + 8 of size 16. Marked root partition: 112 + 15 + 113.")


if __name__ == "__main__":
    check()
