"""Exact coordinates of the two hosts, circular parent and four exterior edits."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chanpak_marked_product_switch_20261202"))
from one_arc_check import path_counts

LEFT = (234, 252, 249, 240, 161, 192, 16, 64)
RIGHT = (6, 4, 0)
SELECTED, TERMINALS = 30, 6
PAIRS = ((9, 12), (1, 0), (3, 0), (4, 6))
ORDER = (9, 10, 11, 1, 2, 3, 4, 12, 0, 5, 7, 6)


def transpose(rows):
    full = (1 << len(rows)) - 1
    return tuple(full ^ row ^ (1 << i) for i, row in enumerate(rows))


def chain(n):
    return tuple((1 << n) - (2 << i) for i in range(n))


def host(payload, left=LEFT, selected=SELECTED, right=RIGHT, terminals=TERMINALS):
    w = len(left) + len(payload)
    y = w + len(right)
    front = ((1 << y) - 1) ^ ((1 << len(left)) - 1)
    back = ((1 << (y + 1)) - 1) ^ ((1 << w) - 1)
    rows = [r | front | ((1 - (selected >> i & 1)) << y) for i, r in enumerate(left)]
    rows += [(r << len(left)) | back for r in payload]
    rows += [(r << w) | ((terminals >> i & 1) << y) for i, r in enumerate(right)]
    return tuple(rows + [selected | ((((1 << len(right)) - 1) ^ terminals) << w)])


def coordinates(left, selected, right, terminals):
    h, ends = path_counts(left)
    _, starts = path_counts(transpose(left))
    alpha = lam = 0
    for prefix in range(len(h)):
        suffix = (len(h) - 1) ^ prefix
        start = sum(count for i, count in enumerate(starts[suffix]) if selected >> i & 1)
        alpha += h[prefix] * start
        lam += sum(count for i, count in enumerate(ends[prefix]) if selected >> i & 1) * start
    g, ends = path_counts(right)
    beta = g[-1]
    for prefix in range(1, len(g)):
        beta += g[(len(g) - 1) ^ prefix] * sum(
            count for i, count in enumerate(ends[prefix]) if terminals >> i & 1)
    y = len(right)
    with_apex = [r | ((terminals >> i & 1) << y) for i, r in enumerate(right)]
    with_apex.append(((1 << y) - 1) ^ terminals)
    return alpha, beta, h[-1], path_counts(with_apex)[0][-1], g[-1], lam


def edit(rows, mask):
    result = list(rows)
    for j, (a, b) in enumerate(PAIRS):
        if mask >> j & 1:
            a += (len(rows)-13) * (a > 8)
            b += (len(rows)-13) * (b > 8)
            result[a] ^= 1 << b
            result[b] ^= 1 << a
    return result


def check():
    for sides, coeff in [((LEFT, SELECTED, RIGHT, TERMINALS), (7168, 7)),
                         ((chain(11), 1, (), 0), (1024, 1))]:
        a, b, h, d, g, lam = coordinates(*sides)
        assert (a*b, h*d-g*lam) == coeff
        print("alpha beta hI d hW lambda", a, b, h, d, g, lam)
    base = host(chain(1))
    print("distance checker input", *base)
    parent = edit(base, 15)
    parent_blocks = ((1, 2, 3, 4), (0, 5, 7, 6, 8, 9, 10, 11), (12,))
    for index, block in enumerate(parent_blocks):
        for position, site in enumerate(block):
            assert all(parent[site] >> later & 1 for later in block[position+1:])
            assert all(parent[site] >> other & 1 for other in parent_blocks[(index+1) % 3])

    intervals = ((0,), (1,), (2,), (3,), (4,), (5, 7), (6,), (8,), (9,), (10, 11), (12,))
    representatives = [block[0] for block in intervals]
    quotient = [sum(1 << j for j, v in enumerate(representatives) if base[u] >> v & 1)
                for u in representatives]
    assert quotient == [2026, 1020, 1017, 1008, 929, 1984, 1936, 1792, 512, 1024, 286]
    for i in range(len(base)):
        for j in range(i):
            same = any(i in block and j in block for block in intervals)
            assert same == ((base[i] ^ base[j]) & ~(1 << i | 1 << j) == 0)
    colors = [0]*len(quotient)
    for expected in (5, 8, 10, 11):
        signatures = [(colors[i], tuple(sorted(colors[j] for j in range(len(colors)) if row >> j & 1)))
                      for i, row in enumerate(quotient)]
        classes = {s: j for j, s in enumerate(sorted(set(signatures)))}
        colors = [classes[s] for s in signatures]
        assert len(classes) == expected
    x = 8
    incoming = transpose(parent)[x]
    for index, i in enumerate(ORDER):
        for j in ORDER[index+1:]:
            assert ((parent[i] >> j) ^ (incoming >> i) ^ (incoming >> j)) & 1
    for m in (1, 2):
        t = 1 << m
        for mask, h in ((15, 1920*t-13), (7, 4824*t-109), (3, 5840*t-141),
                        (1, 8192*t-173), (0, 7168*t+7)):
            assert path_counts(edit(host(chain(m)), mask))[0][-1] == h
    # Test a non-chain payload by direct path counting in both physical boards.
    triangle = (2, 4, 1)
    for sides, scale in [((LEFT, SELECTED, RIGHT, TERMINALS), 7), ((chain(11), 1, (), 0), 1)]:
        h = path_counts(triangle)[0]
        z = sum(v*h[(len(h)-1)^s] for s, v in enumerate(h))
        assert path_counts(host(triangle, *sides))[0][-1] == scale*(1024*z+h[-1])
    print("direct chain and cyclic payload checks passed")


if __name__ == "__main__":
    check()
