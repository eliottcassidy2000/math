"""Decode the closing fibers in the archived exact seven-vertex class census."""
import csv
from collections import Counter
from itertools import combinations, permutations
from math import isqrt, lcm
from pathlib import Path

EXPERIMENTS = Path(__file__).resolve().parents[3] / "04-computation" / "experiments"
SEVEN = range(7)


def from_mask(mask):
    rows = [0] * 7
    for bit, (u, v) in enumerate(combinations(SEVEN, 2)):
        if not mask & (1 << (20 - bit)):
            u, v = v, u
        rows[u] |= 1 << v
    return rows


def cycles(rows):
    result = []
    for tail in permutations(range(1, 7)):
        cycle = (0,) + tail
        if all(rows[u] & (1 << v) for u, v in zip(cycle, cycle[1:] + (0,))):
            result.append(cycle)
    return result


def multiplier_multiplicities(p):
    # Allowable steps choose exactly one member of each inverse pair.
    # Reduce cyclic selectors to affine isomorphism by multiplication.
    pairs = (p - 1) // 2
    observed = set()
    residues = Counter()
    for mask in range(1 << pairs):
        steps = frozenset(p-i if mask >> (i-1) & 1 else i for i in range(1, pairs+1))
        if steps in observed:
            continue
        orbit = {frozenset((u*s) % p for s in steps) for u in range(1, p)}
        observed.update(orbit)
        residues[len(orbit) // 2] += 1
    return residues


def main():
    assert multiplier_multiplicities(7) == {1: 1, 3: 1}
    assert multiplier_multiplicities(23) == {1: 1, 11: 93}
    assert 2 * lcm(1, 3, 21, 55) + 1 == 2311
    assert not any(2311 % q == 0 for q in range(2, isqrt(2311)+1))
    assert (2**21 - 2**7 - 2**3 + 2) // 42 == 49929

    closed = Counter()
    self_converse = Counter()
    families = {}
    exceptions = []
    with (EXPERIMENTS / "tiling_line_metagraph_census_20261020_classes_n7.tsv").open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            mask, aut, h = map(int, (row["canon"], row["Aut"], row["H"]))
            rings = cycles(from_mask(mask))
            count, remainder = divmod(7 * len(rings), aut)
            assert not remainder
            closed[count] += 1
            if int(row["SC"]):
                self_converse[count] += 1
            if count % 7:
                exceptions.append((h, aut, count))
            if h == 55:
                families[mask] = (aut, len(rings), count, 55 - count)
    assert sum(closed.values()) == 456 and closed[7] == 35 and closed[21] == 27
    assert self_converse[7] == 9 and self_converse[21] == 3
    assert sorted(exceptions) == [(175, 7, 17), (189, 21, 8)]
    assert families == {525568: (1, 3, 21, 34), 65794: (1, 3, 21, 34),
                        541349: (1, 2, 14, 41), 532625: (1, 2, 14, 41)}
    print("H55 (Aut, cycles, closed, open):", sorted(families.items()))
    print("classes with 7, 21 closed:", closed[7], closed[21])
    print("nonzero closed mass modulo 7 (H, Aut, closed):", sorted(exceptions))
    for active in ((70, 12, 8, 17, 39, 79, 30), (78, 68, 8, 18, 39, 79, 28)):
        assert len(cycles(active)) == 2


if __name__ == "__main__":
    main()
