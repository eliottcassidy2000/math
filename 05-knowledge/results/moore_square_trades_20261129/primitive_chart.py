"""Construct and certify a full symmetric return group on a low-square board."""
import argparse
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path

N = 57
Q = 56
PAIRS = list(combinations(range(N), 2))
HERE = Path(__file__).resolve().parent


def rotations(path):
    rows = [list(map(int, line.split())) for line in path.read_text().splitlines()]
    assert [len(row) for row in rows] == list(range(56, 0, -1))
    s = [[0] * N for _ in range(N)]
    for i, row in enumerate(rows):
        for j, phase in enumerate(row, i + 1):
            assert 0 <= phase < Q
            s[i][j], s[j][i] = phase, -phase % Q
    return s


def input_board(s):
    return bytearray((s[i][j] + x) % Q for i, j in PAIRS for x in range(Q))


def candidate_swaps(s):
    """Transposing 0 and h changes two costs and two triangle tests."""
    for i, j in PAIRS:
        if i < 3:
            continue
        middle = [k for k in range(N) if k != i and k != j]
        blocked = {(s[i][k] + s[k][j]) % Q for k in middle}
        cost = Counter((s[i][a] + s[a][b] + s[b][j]) % Q
                       for a in middle for b in middle if a != b)
        phase = s[i][j]
        for h in range(1, Q // 2 + 1):
            plus, minus = (phase + h) % Q, (phase - h) % Q
            if gcd(h, Q) != 1 or plus in blocked or minus in blocked:
                continue
            yield cost[plus] + cost[minus] - 2 * cost[phase], i, j, h


def rows_of(data):
    assert len(data) == Q * len(PAIRS)
    rows = [[None] * N for _ in range(N)]
    for index, (i, j) in enumerate(PAIRS):
        row = data[Q * index:Q * (index + 1)]
        assert sorted(row) == list(range(Q))
        inv = bytearray(Q)
        for x, y in enumerate(row):
            inv[y] = x
        rows[i][j], rows[j][i] = row, inv
    return rows


def census(rows):
    twice_squares = 0
    for i, j in PAIRS:
        mult = [bytearray(Q) for _ in range(Q)]
        for k in range(N):
            if k == i or k == j:
                continue
            tail = rows[k][j]
            for x, middle in enumerate(rows[i][k]):
                y = tail[middle]
                twice_squares += mult[x][y]
                mult[x][y] += 1
        assert all(mult[x][y] == 0 for x, y in enumerate(rows[i][j]))
    assert twice_squares % 2 == 0
    return twice_squares // 2


def symmetric_certificate(rows, i, j):
    def loop(a, b):
        return [rows[b][0][rows[a][b][x]] for x in rows[0][a]]
    rotation, twisted = loop(1, 2), loop(i, j)
    r = rotation[0]
    assert gcd(r, Q) == 1 and rotation == [(r + x) % Q for x in range(Q)]
    frequencies = Counter((y - x) % Q for x, y in enumerate(twisted))
    shift, count = frequencies.most_common(1)[0]
    assert count == Q - 2
    a, b = [x for x, y in enumerate(twisted) if (y - x) % Q != shift]
    assert twisted[a] == (b + shift) % Q and twisted[b] == (a + shift) % Q
    assert gcd(b - a, Q) == 1
    print(f'Return generators at branch 0: rotation {r}, rotation {shift} after swap ({a},{b}).')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path, help='upper triangle of cyclic shifts')
    parser.add_argument('--seed', type=Path, help='export cyclic board with one triangle-safe swap')
    parser.add_argument('--rank', type=int, default=0, help='zero-based rank among legal coprime swaps')
    parser.add_argument('--check', type=Path, help='certify the output of a pinned continuation')
    args = parser.parse_args()
    s = rotations(args.table)
    delta, i, j, h = sorted(candidate_swaps(s))[args.rank]
    data = input_board(s)
    n = Q * PAIRS.index((i, j))
    data[n], data[n + h] = data[n + h], data[n]
    if args.seed:
        args.seed.write_bytes(data)
    if args.check:
        data = args.check.read_bytes()
    print(f'Selected swap on ({i},{j}), rows 0 and {h}, square cost {delta}.')
    rows = rows_of(data)
    symmetric_certificate(rows, i, j)
    print('Disjoint triples: 0; disjointness squares:', census(rows))
