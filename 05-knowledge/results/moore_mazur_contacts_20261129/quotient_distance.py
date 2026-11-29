"""Integral certificate of necessary departures from one projected matching table."""
import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent / 'moore_square_trades_20261129' / 'shifts_778680.txt'
PAIRS = list(combinations(range(57), 2))
INDEX = {pair: index for index, pair in enumerate(PAIRS)}


def pair_index(i, j):
    return INDEX[min(i, j), max(i, j)]


def route_bins(path):
    table = [list(map(int, line.split())) for line in path.read_text().splitlines()]
    assert [len(row) for row in table] == list(range(56, 0, -1))
    shifts = [[0] * 57 for _ in range(57)]
    for i, row in enumerate(table):
        for j, value in enumerate(row, i + 1):
            shifts[i][j], shifts[j][i] = value % 28, -value % 28
    bins = []
    histogram = Counter()
    for i, j in PAIRS:
        routes = [[] for _ in range(28)]
        routes[shifts[i][j]].append((pair_index(i, j),))
        for k in range(57):
            if k != i and k != j:
                routes[(shifts[i][k] + shifts[k][j]) % 28].append(
                    (pair_index(i, k), pair_index(k, j)))
        for t, bin_routes in enumerate(routes):
            n = len(bin_routes)
            histogram[n] += 1
            if n > 2:
                strips = sorted(strip for route in bin_routes for strip in route)
                assert len(strips) == len(set(strips))
                bins.append(((i, j, t), n - 2, strips))
    return bins, histogram


def make_certificate(bins, dest):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    rows, cols = zip(*((strip, index) for index, (_, _, strips) in enumerate(bins)
                       for strip in strips))
    mat = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(PAIRS), len(bins))).tocsc()
    rhs = [overflow for _, overflow, _ in bins]
    sol = linprog(-np.array(rhs), A_ub=mat, b_ub=np.ones(len(PAIRS)), method='highs-ipm')
    if not sol.success:
        raise RuntimeError(sol.message)
    with dest.open('w') as out:
        for ((i, j, t), _, _), w in zip(bins, sol.x):
            value = int(w * 1_000_000)
            if value > 0:
                print(i, j, t, value, file=out)


def check(bins, weights):
    loads = [0] * len(PAIRS)
    demand = 0
    read = set()
    for key, overflow, strips in bins:
        if key not in weights:
            continue
        weight = weights[key]
        assert weight > 0
        read.add(key)
        demand += weight * overflow
        for strip in strips:
            loads[strip] += weight
    assert read == weights.keys()
    peak = max(loads)
    return demand, peak, (56*demand+peak-1)//peak, (demand+peak-1)//peak


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--table', type=Path, default=DEFAULT)
    parser.add_argument('--weights', type=Path, default=HERE/'quotient_weights.txt')
    parser.add_argument('--generate', action='store_true')
    args = parser.parse_args()
    bins, histogram = route_bins(args.table)
    print('Projected direct-and-two-step multiplicities:', sorted(histogram.items()), flush=True)
    print('Uniform weights:', check(bins, {key: 1 for key, _, _ in bins}), flush=True)
    if args.generate:
        make_certificate(bins, args.weights)
    weights = {}
    for line in args.weights.read_text().splitlines():
        i, j, t, w = map(int, line.split())
        assert (i, j, t) not in weights
        weights[i, j, t] = w
    print('Weighted demand, maximum load, minimum contacts and strips:', check(bins, weights))
