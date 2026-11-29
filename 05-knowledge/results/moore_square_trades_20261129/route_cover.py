"""Exact lower bound on the physical support of a square-free endpoint repair."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
Q = 56
BRANCHES = range(57)


def check(data):
    pairs = list(combinations(BRANCHES, 2))
    assert len(data) == len(pairs) * Q
    a = [[0] * 57 for _ in BRANCHES]
    edge = [[-1] * 57 for _ in BRANCHES]
    for index, (i, j) in enumerate(pairs):
        row = data[Q * index:Q * (index + 1)]
        assert all(target == (x + row[0]) % Q for x, target in enumerate(row))
        a[i][j], a[j][i] = row[0], -row[0] % Q
        edge[i][j] = edge[j][i] = index

    weights = dict(tuple(map(int, line.split())) for line in
                   (ROOT / 'route_weights.txt').read_text().splitlines())
    assert len(weights) == 1596 and min(weights.values()) > 0
    loads = [0] * len(pairs)
    demand = cursor = 0
    histogram = Counter()
    for i, j in pairs:
        routes = [[] for _ in range(Q)]
        for k in BRANCHES:
            if k != i and k != j:
                routes[(a[i][k] + a[k][j]) % Q].append(k)
        assert not routes[a[i][j]]
        for intermediates in routes:
            multiplicity = len(intermediates)
            histogram[multiplicity] += 1
            if multiplicity < 2:
                continue
            weight = weights.get(cursor, 0)
            cursor += 1
            demand += weight * (multiplicity - 1)
            for k in intermediates:
                loads[edge[i][k]] += weight
                loads[edge[j][k]] += weight
    assert max(weights) < cursor
    assert (demand, max(loads)) == (538694420, 999999)
    boards = (demand + max(loads) - 1) // max(loads)
    contacts = (Q * demand + max(loads) - 1) // max(loads)
    assert (boards, contacts) == (539, 30167)
    print('Route multiplicities:', sorted(histogram.items()))
    print('Weighted destruction demand and maximum edge load:', demand, max(loads))
    print('Minimum changed branch matchings and physical old edges:', boards, contacts)


if __name__ == '__main__':
    check(Path(sys.argv[1]).read_bytes())
