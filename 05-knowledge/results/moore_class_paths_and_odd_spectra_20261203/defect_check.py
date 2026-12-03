"""Measure the Moore equation on every Hamilton marking of one Petersen class."""
from collections import Counter
from itertools import combinations
from math import factorial

from arithmetic_check import iter_paths


def counts():
    tournament = [1958,884,1784,1395,1569,960,1937,1306,532,1160,290]
    degree = 3
    size = 10
    pairs = list(combinations(range(size),2))
    distribution = Counter()
    fixed_budget = Counter()
    for path in iter_paths(tournament):
        rows = [0]*size
        for i,j in pairs:
            if tournament[path[j+1]] & (1 << path[i]):
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        twice_edges = sum(row.bit_count() for row in rows)
        squared = sum((row.bit_count()-degree)**2 for row in rows)
        triangle_incidences = 0
        square_diagonals = 0
        for i,j in pairs:
            common = (rows[i] & rows[j]).bit_count()
            edge = (rows[i] >> j) & 1
            squared += 2*(common+edge-1)**2
            triangle_incidences += common*edge
            square_diagonals += common*(common-1)//2
        triangles = triangle_incidences//3
        squares = square_diagonals//2
        assert squared == 12*triangles+8*squares+2*degree*(size*degree-twice_edges)
        distribution[squared] += 1
        if twice_edges == size*degree:
            fixed_budget[squared] += 1
    assert sum(distribution.values()) == 43283 and distribution[0] == 7
    print("First eight defect coefficients:", sorted(distribution.items())[:8])
    print("Same number of edges:",sum(fixed_budget.values()),"; zero defect:",fixed_budget[0])
    assert 64*3250//(57**2+64) == 62
    assert 3126*factorial(1450) > 538*10**3957


if __name__ == "__main__":
    counts()
