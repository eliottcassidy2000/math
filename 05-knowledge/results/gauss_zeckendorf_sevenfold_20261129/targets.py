#!/usr/bin/env python3
"""Certify the three least-prime selections and replay their F1 witnesses."""

import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
B = 4_294_969_295
B_HIGH = 34_359_740_367
# (floor of strict cutoff, prescribed prime, lower F1 address, sevenfold F1 address)
TARGETS = (
    (B // 7, 613_567_049, (3, 115_822_557), (73, 37_888_599)),
    (B, 4_294_969_319, (1, 3_778_810_044), (1, 21_256_812_458)),
    (B_HIGH, 34_359_740_407, (1, 20_223_111_347), (1, 196_920_560_356)),
)


def require(condition, label):
    if not condition:
        raise ValueError(label)


def least_divisor(n):
    if n % 2 == 0:
        return 2
    return next((d for d in range(3, isqrt(n) + 1, 2) if n % d == 0), n)


def strongly_connected(rows):
    for reverse in (False, True):
        reached, active = {0}, [0]
        while active:
            current = active.pop()
            for neighbor in range(len(rows)):
                u, v = (neighbor, current) if reverse else (current, neighbor)
                if neighbor not in reached and rows[u] & (1 << v):
                    reached.add(neighbor)
                    active.append(neighbor)
        if len(reached) != len(rows):
            return False
    return True


def main():
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(HERE.parent / "chanpak_prime_frontier_selector_20261118"))
    from join_loads import analyze
    from density import FRONTIER_PRIMES, RIBBON_PRIME

    q, p, s = [row[1] for row in TARGETS]
    require(B // 7 < q <= B < p < s, "old and fresh prime banks")
    coordinates = [q, p, s, RIBBON_PRIME, *FRONTIER_PRIMES]
    require(len(set(coordinates)) == len(coordinates), "distinct prime coordinates")

    atlas = HERE.parent / "chanpak_moonshine_prime_blocks_20261118/frontier_guard_witnesses.json"
    archived_upper = json.loads(atlas.read_text())[0]
    for floor, p, lower, upper in TARGETS:
        require(all(least_divisor(n) < n for n in range(floor + 1, p)), "prime gap")
        require(least_divisor(p) == p, "prime endpoint")
        for target, address in ((p, lower), (7*p, upper)):
            witness = analyze(*address)
            require(witness["H"] == target, "F1 path count")
            require(strongly_connected(witness["rows"]), "strong connectivity")
            if target == archived_upper["sevenfold"]:
                require(witness["rows"] == archived_upper["rows"], "atlas adjacency receipt")
            print(f"H={target} order={witness['order']} F1={address}")


if __name__ == "__main__":
    main()
