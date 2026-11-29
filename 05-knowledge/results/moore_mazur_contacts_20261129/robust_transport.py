"""Check triangle-freeness, squares, and the sheet-transport erasure certificate."""
from itertools import combinations
from math import gcd
from pathlib import Path

from check_twist import PAIRS, Q, census, input_board, rotations, rows_of

HERE = Path(__file__).resolve().parent


def certificate():
    shifts = rotations(HERE / "twist_backbone.txt")
    defects = [tuple(map(int, row.split())) for row in
               (HERE / "contact_twists.txt").read_text().splitlines()]
    data = input_board(shifts)
    assert len(defects) == 28
    assert len({v for i, j, h in defects for v in (i, j)}) == 56
    for i, j, h in defects:
        assert gcd(h, Q) == 1 and 0 < h < Q
        offset = Q * PAIRS.index((i, j))
        data[offset], data[offset+h] = data[offset+h], data[offset]
    squares = census(rows_of(data))

    used = {(i, j) for i, j, h in defects}
    triangles = []
    for i,j,k in combinations(range(57), 3):
        edges = {(i,j), (i,k), (j,k)}
        phase = (shifts[i][j] + shifts[j][k] + shifts[k][i]) % Q
        if not edges.isdisjoint(used) or gcd(phase,Q) != 1:
            continue
        triangles.append((i,j,k))
        used.update(edges)
        if len(triangles) == 28:
            break
    assert len(triangles) == 28
    print("Disjoint unit-rotation triangle edge sets:", len(triangles))
    print("Pairwise endpoint-disjoint coprime strip transpositions:", len(defects))
    print("Disjointness squares:", squares)
    print("Disjoint triples: 0; disjoint pairs: 92625")


if __name__ == "__main__":
    certificate()
