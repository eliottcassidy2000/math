"""All-length fixed-root transfer of the nine-site squares and the exact E61 boundary."""
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path

from target_words import height, registers, solve_differences, summarize

PERFECT = 2**60 * (2**61 - 1)


def squares():
    receipt = Path(__file__).with_name("cube_search_receipt.txt")
    for line in receipt.read_text().splitlines():
        if not line.startswith("S 9 "):
            continue
        _, _, lower, bits, i, j = line.split()
        corners = []
        for mask in range(4):
            rows = [0] * 9
            for b, (x, y) in enumerate(combinations(range(9), 2)):
                forward = int(bits[b]) ^ (b == int(i) and mask & 1 != 0) ^ (b == int(j) and mask & 2 != 0)
                if not forward:
                    x, y = y, x
                rows[x] |= 1 << y
            corners.append(registers(tuple(rows)))
        assert [c[0][0] - int(lower) for c in corners] == [0, 2, 2, 4]
        yield corners


def target_pair(states, goals):
    for p in (0, 1):
        (a, b, c), (u, v, z) = [(u, -g, goal - h + e*p) for (h, e, u, g), goal in zip(states, goals)]
        det = a*v - b*u
        if det:
            numerator = c*v - b*z
            x, rem = divmod(numerator, det)
            if rem or x < 0 or x % 2 != p:
                yield "integer rejected", None
            elif all(height(s, x) == goal for s, goal in zip(states, goals)):
                yield "witness", x
            else:
                yield "actual word rejected", None
        elif a*z != c*u or (c - p*a) % gcd(2*a, b):
            yield "singular rejected", None
        else:
            yield "scalar", (states[0], goals[0], p)


def isolation(state, target):
    """Any word giving target, either setting of any additional root arc."""
    h, e, u, g = state
    assert u > 2*g and 0 <= e <= g
    n = target.bit_length()
    lower = None
    for i in range(n + 1):
        scale = 1 << i
        denominator = 2*u*scale
        y_min = max(0, -((h + denominator - target) // denominator))
        y_max = (target - h) // (2*(u-g)*scale - 2*g)
        left = (u-g)*scale - e*(i == 0) - g*(y_max + 1)
        right = u*scale - g*y_min
        result = max(0, left, -right), i
        lower = result if lower is None else min(lower, result)
    # Beyond n any addressed high bit was zero and its suffix is empty.
    assert (u-g)*(1 << (n+1)) - g > lower[0]
    return lower


def run():
    decisions, scalar = Counter(), Counter()
    root_count = 0
    for corners in squares():
        for root in range(9):
            root_count += 1
            states = [corner[root] for corner in corners]
            finite, rays = solve_differences(states, (2, 2, 4))
            assert summarize(finite, rays) == ([states[0][0]], [])
            for a, b in ((0, 1), (0, 2), (1, 3), (2, 3)):
                for sign in (1, -1):
                    goals = (PERFECT - sign, PERFECT + sign)
                    for verdict, obj in target_pair((states[a], states[b]), goals):
                        decisions[verdict] += 1
                        if verdict == "scalar":
                            scalar[obj] += 1
    assert root_count == 684 and "witness" not in decisions
    print("rooted squares at their original lower count:", root_count)
    print("initial edge E61 decisions:", dict(decisions))
    for (state, target, p), mult in scalar.items():
        print("unresolved scalar:", state, "target-E", target - PERFECT, "parity", p, "multiplicity", mult)
    for seed in [(175, 15, 209, 15), (921, 43, 1005, 43), (1431, 80, 4166, 313)]:
        print("all-contact isolation at E61-1:", seed, isolation(seed, PERFECT - 1))


if __name__ == "__main__":
    run()
