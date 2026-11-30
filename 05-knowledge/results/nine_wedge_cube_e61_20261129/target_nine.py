"""All-length fixed-root transfer of the nine-site squares and the exact E61 boundary."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path

from target_words import height, registers, solve_differences, summarize

PERFECT = 2**60 * (2**61 - 1)


def squares(receipt, ten, order=9):
    for line in receipt.read_text().splitlines():
        if not line.startswith("L 9 " if ten else f"S {order} "):
            continue
        if ten:
            _, _, bits, i, j, contact, lower = line.split()
            contact = int(contact)
        else:
            _, _, lower, bits, i, j = line.split()
        corners = []
        for mask in range(4):
            rows = [0] * order
            for slot, (x, y) in enumerate(combinations(range(order), 2)):
                forward = int(bits[slot]) ^ (slot == int(i) and mask & 1 != 0) ^ (slot == int(j) and mask & 2 != 0)
                if not forward:
                    x, y = y, x
                rows[x] |= 1 << y
            if ten:
                rows = [r | ((contact >> i & 1) << 9) for i, r in enumerate(rows)]
                rows.append(contact ^ 511)
            corners.append(registers(tuple(rows)))
        assert [c[0][0] - int(lower) for c in corners] == [0, 2, 2, 4]
        yield corners


def target_pair(states, goals):
    for p in (0, 1):
        equations = [(u, -g, goal - h + e*p) for (h, e, u, g), goal in zip(states, goals)]
        a, b, c = equations[0]
        other = next(((u, v, z) for u, v, z in equations[1:] if a*v != b*u), None)
        if other is not None:
            u, v, z = other
            numerator = c*v - b*z
            x, rem = divmod(numerator, a*v - b*u)
            if rem or x < 0 or x % 2 != p:
                yield "integer rejected", None
            elif all(height(s, x) == goal for s, goal in zip(states, goals)):
                yield "witness", x
            else:
                yield "actual word rejected", None
        elif any(a*z != c*u for u, v, z in equations[1:]) or (c - p*a) % gcd(2*a, b):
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


def run(receipt, ten, order=9):
    decisions, scalar = Counter(), Counter()
    root_count = 0
    for corners in squares(receipt, ten, order):
        for root in range(10 if ten else order):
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
    assert root_count == (2720 if ten else 684 if order == 9 else 2500) and "witness" not in decisions
    print("rooted squares at their original lower count:", root_count)
    print("initial edge E61 decisions:", dict(decisions))
    for (state, target, p), mult in scalar.items():
        print("unresolved scalar:", state, "target-E", target - PERFECT, "parity", p, "multiplicity", mult)
    for seed in [(175, 15, 209, 15), (921, 43, 1005, 43), (1431, 80, 4166, 313)]:
        print("all-contact isolation at E61-1:", seed, isolation(seed, PERFECT - 1))


def free_contacts(receipt):
    decisions, admissible_slopes = Counter(), Counter()
    with receipt.open() as source:
        for line in source:
            numbers = list(map(int, line.split()))
            multiplicity = numbers[0]
            states = [numbers[i:i+4] for i in range(1, 17, 4)]
            assert len(numbers) == 17
            for a in (-2, 2):
                for b in (-2, 2):
                    for p in (0, 1):
                        h0, e0, u0, g0 = states[0]
                        equations = [(u-u0, g-g0, d-h+h0+(e-e0)*p)
                                     for (h, e, u, g), d in zip(states, (0, a, b, a+b))]
                        row = next(((u, g, c) for u, g, c in equations if u or g), None)
                        if row is None:
                            assert any(c for _, _, c in equations)
                        else:
                            u, g, c = row
                            consistent = all(u*z == v*c and g*z == w*c for v, w, z in equations)
                            if consistent and g and 0 <= Fraction(u, g) <= 1:
                                admissible_slopes[Fraction(u, g)] += multiplicity
                    for seam in {a//2, b//2, a+b//2, b+a//2}:
                        goals = [PERFECT - seam + delta for delta in (0, a, b, a+b)]
                        for verdict, _ in target_pair(states, goals):
                            decisions[verdict] += multiplicity
    print("recovery after arbitrary contact, rank-one or zero charts:", dict(decisions))
    print("consistent rank-one slope/parity incidences in [0,1]:", dict(admissible_slopes))
    assert set(admissible_slopes) <= {0, 1}
    assert not decisions["witness"] and not decisions["scalar"]


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--ten-lifts", type=Path, help="receipt produced by cube_search_lift --words")
    parser.add_argument("--order-ten", type=Path, help="full order-ten square census")
    parser.add_argument("--free-states", type=Path, help="slope systems emitted by target_recovery.cpp")
    args = parser.parse_args()
    if args.free_states:
        free_contacts(args.free_states)
        raise SystemExit
    run(args.ten_lifts or args.order_ten or Path(__file__).with_name("cube_search_receipt.txt"), args.ten_lifts is not None, 10 if args.order_ten else 9)
