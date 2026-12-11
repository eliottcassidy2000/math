"""Partition every shell edge at small odd binary exponents by its actual label."""
from collections import Counter
from itertools import combinations
from math import comb

from petersen_circles import multiply, power


def partition(m, modulus):
    q = 1 << m
    units = set()
    for x in range(1, q*q):
        units.add(power(x, q-1, modulus))
        if len(units) == q+1:
            break
    assert len(units) == q+1 and all(power(x, q+1, modulus) == 1 for x in units)
    omega = next(x for x in units if x != 1 and multiply(x, x, modulus) == x ^ 1)
    direction = {x: min(x, multiply(x, omega, modulus), x ^ multiply(x, omega, modulus))
                 for x in units}
    shell = {a ^ b: (a, b) for a, b in combinations(units, 2)
             if direction[a] != direction[b]}
    grids = comb((q + 1) // 3, 2)
    assert len(shell) == 9 * grids
    grid_edges = 0
    petersen = Counter()
    projective = Counter()
    for vertex, pair in shell.items():
        starts = set(pair)
        for label in units:
            end = vertex ^ label
            if end <= vertex or end not in shell:
                continue
            other = set(shell[end])
            if starts & other:
                assert {direction[x] for x in starts} == {direction[x] for x in other}
                grid_edges += 1
            else:
                block = frozenset(starts | other | {label})
                support = tuple(sorted(direction[x] for x in block))
                assert len(block) == len(set(support)) == 5
                petersen[block] += 1
                projective[support] += 1
    assert grid_edges == 18 * grids
    assert all(n == 15 for n in petersen.values())
    assert all(n == 45 for n in projective.values())
    return len(shell), grids, len(petersen), len(projective)


if __name__ == '__main__':
    for m, modulus in ((1, 7), (3, 0x43), (5, 0x409), (7, 0x402b)):
        print(m, *partition(m, modulus))
