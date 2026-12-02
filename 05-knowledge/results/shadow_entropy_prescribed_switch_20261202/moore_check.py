"""Exact numerical inequalities and literal smaller Moore-graph marking controls."""

import sys
from itertools import combinations
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moore_even_odd_pentagon_20261202"))
from two_graph_check import hoffman_singleton, petersen


def integer_bounds():
    eligible = set()
    for q in range(85, 121):
        for m in range(1, 58):
            active = max(114, 1+2*m, 1+m*(58-m), 1+(57-m)**2)
            if 2*q < active + m - 1:
                continue
            if m <= 55:
                assert m == 55
                excess = 2*q-m-(active-1)
                # div(2) avoided on both sides.
                pair_bound_twice = (excess+3)*(m+excess)
                assert 2*comb(m,2) > pair_bound_twice
                continue
            spare = q-2*m+1
            if spare < 0:
                continue
            assert 3*m > 2*(m-1+spare) and m > 2*spare + 3
            leaves = m-1-2*spare
            assert leaves >= 3
            assert m+2*leaves+active-3 > 2*q
            residual = 2*q + 224-8*leaves
            assert residual < 170
            eligible.add(m)
    assert eligible == {56,57}
    n,d = 3250,57
    assert comb(n,2) == 5279625
    assert 224*3136 == 702464 < 242*(n-4*d)
    assert comb(n,3)-n*d*(n-2) > 702464
    assert n*(n-2)//4 - n*d > n*d
    print("sharp lower shell arithmetic", sorted(eligible), 224, 702464, comb(n,2))


def swap_controls(rows):
    n = len(rows)
    d = sum(rows[0])
    edges = {(i,j) for i,j in combinations(range(n),2) if rows[i][j]}
    all_vertices = set(range(n))
    seen = set()
    triples = list(combinations(range(n),3))
    for i,j in combinations(range(n), 2):
        def move(v):
            return j if v == i else i if v == j else v

        edited = {tuple(sorted((move(x),move(y)))) for x,y in edges}
        change = edges ^ edited
        small = {i,j}
        middle = {v for v in all_vertices-small if rows[i][v] != rows[j][v]}
        rest = all_vertices-small-middle
        assert len(change) == 4*(d-1) and len(middle) == 2*(d-1)
        assert change == {tuple(sorted((x,y))) for x in small for y in middle}
        # Direct triple-skew product changes. Accumulate the non-cooccurrences,
        # which must recover the original parts without accessing their labels.
        neighbors = [set() for _ in range(n)]
        count = 0
        for x,y,z in triples:
            if ((x,y) in change) ^ ((x,z) in change) ^ ((y,z) in change):
                count += 1
                neighbors[x].update((y,z))
                neighbors[y].update((x,z))
                neighbors[z].update((x,y))
        parts = {frozenset(all_vertices-adj) for adj in neighbors}
        assert parts == {frozenset(small),frozenset(middle),frozenset(rest)}
        assert count == 4*(d-1)*(n-2*d)
        seen.add(frozenset(change))
    assert len(seen) == comb(n,2)
    print("literal swaps", n, len(seen), "changed pairs", 4*(d-1), "changed triples", count)


if __name__ == "__main__":
    integer_bounds()
    swap_controls(petersen())
    swap_controls(hoffman_singleton())
