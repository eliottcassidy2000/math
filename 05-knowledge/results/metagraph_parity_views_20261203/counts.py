"""Compute the node-size and endpoint-multiplicity spectra from the repo's exact census."""
import argparse
from collections import Counter
from itertools import combinations
from math import comb, log2
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parent.parent
census = run_path(str(BASE / 'metagraph_directed_triads_20261129' / 'small_census.py'))['census']


def histogram(nodes, ordinary):
    answer = Counter()
    for size, _, fixed in nodes.values():
        if ordinary and not fixed:
            answer[size // 2] += 2
        else:
            answer[size] += 1
    return dict(sorted(answer.items()))


def line_histogram(incidences, node_count):
    """Number of unordered node pairs, including diagonals, of each multiplicity."""
    frequencies = Counter()
    for (u, v), count in incidences.items():
        if u > v:
            continue
        if u == v:
            assert count % 2 == 0
        frequencies[count // 2 if u == v else count] += 1
    frequencies[0] = comb(node_count + 1, 2) - sum(frequencies.values())
    assert sum(k * v for k, v in frequencies.items()) * 2 == sum(incidences.values())
    return dict(sorted(frequencies.items()))


def decomposable_counts(n):
    """Return all and blue tilings with more than one strong component."""
    all_tilings = [1] + [2 ** comb(k - 1, 2) for k in range(1, n + 1)]
    blue_tilings = [1] + [2 ** ((k - 1) ** 2 // 4) for k in range(1, n + 1)]
    strong = [0]
    for size in range(1, n + 1):
        decomposable = sum(strong[k] * all_tilings[size - k] for k in range(1, size))
        strong.append(all_tilings[size] - decomposable)
    blue = sum(strong[k] * blue_tilings[n - 2 * k] for k in range(1, n // 2 + 1))
    return all_tilings[n] - strong[n], blue


def report(n, detailed):
    nodes, layers, _ = census(n)
    tables = []
    for color, layer in enumerate(layers):
        directed = Counter()
        for (u, v), e in layer.items():
            multiplicity = (1 + color) * e
            directed[u, v] += multiplicity
            directed[v, u] += multiplicity
        tables.append(directed)
    blue, black = tables
    all_lines = blue + black
    m = comb(n-1, 2)
    b = (n-1)**2 // 4
    assert sum(all_lines.values()) == 2**m and sum(blue.values()) == 2**b
    ordinary = histogram(nodes, True)
    sc = sum(bool(fix) for _, _, fix in nodes.values())
    assert sum(k*v for k, v in ordinary.items()) == 2**m
    assert 2*len(nodes) == sc + sum(ordinary.values())
    chords = [(u, v) for u, v in combinations(range(n), 2) if v > u + 1]
    cuts = [sum(1 << k for k, (u, v) in enumerate(chords) if u <= i < v) for i in range(n-1)]
    weak = {u for u in nodes if any(u & cut == 0 for cut in cuts)}
    weak_all, weak_blue = decomposable_counts(n)
    assert (weak_all, weak_blue) == (sum(nodes[u][0] for u in weak), sum(nodes[u][2] for u in weak))
    assert not any(u in weak and v in weak for u, v in all_lines)

    def uncertainty(table):
        return sum(x * log2(x) for x in table.values()) / sum(table.values())

    def buckets(table):
        return len({tuple(sorted(e)) for e in table})

    rooted_one = sum(size * log2(size) for size, _, _ in nodes.values()) / (2**m)
    optimal_orbits = sum(deg for (u, v), deg in all_lines.items()
                         if u != v and (deg == 1 or (deg == 2 and (u, v) not in blue)))
    print(f"{n}: classes {sum(ordinary.values())}, self-converse {sc}, merged {len(nodes)}, "
          f"tilings {2**m}, blue/black lines {2**(b-1)}/{2**(m-1)-2**(b-1)}, "
          f"occupied merged pairs {buckets(all_lines)}")
    print(f"  hidden bits: one merged owner {rooted_one:.6f}; both ordered {uncertainty(all_lines):.6f}; "
          f"blue-only both ordered {uncertainty(blue):.6f}; only forced orbit and distinct ends "
          f"{optimal_orbits}/{2**m}.")
    print(f"  lines touching a decomposable node: blue {weak_blue}, black {weak_all - weak_blue}.")
    if detailed:
        print("  ordinary class fibre histogram", ordinary)
        print("  merged fibre histogram", histogram(nodes, False))
        joint = Counter((fixed, size - fixed) for size, _, fixed in nodes.values())
        print("  merged nodes by (blue incidences, black incidences)", dict(sorted(joint.items())))
        print("  ordered merged endpoint multiplicity histogram", dict(sorted(Counter(all_lines.values()).items())))
        for name, table in [("all", all_lines), ("blue", blue), ("black", black)]:
            print(f"  unordered merged pairs by number of {name} lines", line_histogram(table, len(nodes)))
    return buckets(all_lines)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-order', type=int, default=7, choices=range(3, 9))
    parser.add_argument('--histograms', action='store_true')
    args = parser.parse_args()
    expected = {3: 1, 4: 3, 5: 20, 6: 183, 7: 6076, 8: 438216}
    for n in range(3, args.max_order + 1):
        assert report(n, args.histograms) == expected[n]
