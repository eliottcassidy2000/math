"""Check edge-grid parity, the recovery of grid lines, and rectangle switches."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "nested_moore_shells_edge_grid_20261126"))
from nested_shells import hs, petersen


def indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


def square(rows):
    output = []
    for row in rows:
        total = 0
        for i in indices(row):
            total ^= rows[i]
        output.append(total)
    return output


def plus_identity(rows):
    return [row ^ (1 << i) for i, row in enumerate(rows)]


def route_parity(rows):
    return [a ^ b for a, b in zip(rows, square(rows))]


def basis(rows):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length() - 1
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    return list(pivots.values())


def jordan_blocks(rows):
    rank = len(basis(rows))
    doubles = rank - len(basis(square(rows)))
    return len(rows) - rank - doubles, doubles


def grid(graph, x, y):
    """Use graph vertex order, independently of row and column labels."""
    left = graph[x] - {y}
    right = graph[y] - {x}
    labels = {next(iter(graph[a] & graph[b])): (a, b) for a in left for b in right}
    cells = sorted(labels)
    rows = [sum(1 << j for j, w in enumerate(cells) if w in graph[v]) for v in cells]
    return [labels[v] for v in cells], rows


def switch_rectangle(rows, support):
    # T X T = X + s (Xs)^T + (Xs) s^T for T=I+ss^T and alternating X.
    image = sum(((row & support).bit_count() % 2) << i for i, row in enumerate(rows))
    return [row ^ (image if support >> i & 1 else 0)
            ^ (support if image >> i & 1 else 0) for i, row in enumerate(rows)]


def check_rectangles(labels, rows, m):
    parity = route_parity(rows)
    index = {k: i for i, k in enumerate(labels)}
    rectangles = 0
    for x, y in combinations(sorted({a for a, _ in labels}), 2):
        for u, v in combinations(sorted({b for _, b in labels}), 2):
            support = sum(1 << index[a, b] for a in (x, y) for b in (u, v))
            after = switch_rectangle(rows, support)
            assert route_parity(after) == parity
            assert all(not (row >> i & 1) for i, row in enumerate(after))
            delta = Counter(new.bit_count()-old.bit_count()
                            for i, (old, new) in enumerate(zip(rows, after))
                            if not (support >> i & 1))
            assert delta[2] == 4*(m-2) and not set(delta) - {0, 2}
            if m >= 6:
                assert sum(row.bit_count()**2 for row in after) > m*m*(m-1)**2
            rectangles += 1
    return rectangles


def check_model(name, graph, m):
    roots = 0
    for x, neighbors in enumerate(graph):
        for y in sorted(neighbors):
            if x >= y:
                continue
            labels, X = grid(graph, x, y)
            N = route_parity(X)
            words = [0]
            for v in basis(N):
                words += [w ^ v for w in words]
            all_ones = (1 << len(X)) - 1
            rook = [sum(1 << j for j, (c, d) in enumerate(labels)
                        if (a == c) != (b == d)) for a, b in labels]
            assert all(n ^ all_ones == k for n, k in zip(N, rook))
            singular = jordan_blocks(X), jordan_blocks(plus_identity(X))
            assert singular == (((0, 0), (0, 2)) if m == 2 else ((16, 0), (0, 10)))
            assert len(words) == 1 << (2*m-2)
            if m == 6:
                weights = Counter(w.bit_count() for w in words)
                assert min(set(weights)-{0}) == 10 and weights[10] == 36 and weights[12] == 30
                minimum = [w for w in words if w.bit_count() == 10]
                assert set(minimum) == set(rook)
                for a, b in combinations(range(len(X)), 2):
                    hits = sum((w >> a & 1) & (w >> b & 1) for w in minimum)
                    assert hits == (4 if rook[a] >> b & 1 else 2)
            if roots == 0:
                rectangles = check_rectangles(labels, X, m)
            roots += 1
    print(name, "root edges", roots, "Jordan (single,double) at 0,1", singular,
          "rectangle switches at first edge", rectangles)


if __name__ == "__main__":
    check_model("Petersen", petersen(), 2)
    check_model("Hoffman–Singleton", hs(), 6)
