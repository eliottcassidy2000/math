"""Expand a reciprocal cyclic chart's squares via its path multiplicities."""
import sys
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path


def census(path):
    upper = [list(map(int, line.split())) for line in path.read_text().splitlines()]
    shifts = [[0] * 57 for _ in range(57)]
    assert len(upper) == 56
    for i, row in enumerate(upper):
        assert len(row) == 56 - i
        for j, value in enumerate(row, i + 1):
            assert 0 <= value < 56
            shifts[i][j], shifts[j][i] = value, -value % 56
    twice_squares = triangles_times_three = 0
    for i, j in combinations(range(57), 2):
        routes = Counter((shifts[i][k] + shifts[k][j]) % 56
                         for k in range(57) if k != i and k != j)
        triangles_times_three += 56 * routes[shifts[i][j]]
        twice_squares += 56 * sum(comb(count, 2) for count in routes.values())
    assert triangles_times_three % 3 == twice_squares % 2 == 0
    return triangles_times_three // 3, twice_squares // 2


if __name__ == '__main__':
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('shifts_778680.txt')
    triples, squares = census(path)
    print('Disjoint triples and disjointness squares:', triples, squares)
    assert triples == 0
    if len(sys.argv) == 1:
        assert squares == 778_680
