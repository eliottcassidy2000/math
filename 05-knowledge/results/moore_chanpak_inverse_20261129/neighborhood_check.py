"""Exact positive controls for the Moore marks and the independent scalar witness."""
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'moore57_thirteen_20261125'))
from moore_chart import hoffman_edge


def check_neighborhoods(vertices, adjacent):
    neighborhoods = {v: {u for u in vertices if adjacent(u, v)} for v in vertices}
    marked_arcs = {}
    disjoint_pairs = 0
    for v, support in neighborhoods.items():
        word = tuple(sorted(support))
        for a, b in zip(word, word[1:] + word[:1]):
            key = frozenset((a, b))
            assert key not in marked_arcs
            marked_arcs[key] = (a, b)
    for u, v in combinations(vertices, 2):
        common = neighborhoods[u] & neighborhoods[v]
        assert len(common) == 1 - int(adjacent(u, v))
        disjoint_pairs += not common
    return 1 + 2 * len(vertices) + 4 * disjoint_pairs


def hamiltonian_paths(out):
    n = len(out)
    for i in range(n):
        assert not (out[i] >> i) & 1
        for j in range(i):
            assert ((out[i] >> j) ^ (out[j] >> i)) & 1
    dp = [[0] * n for _ in range(1 << n)]
    for v in range(n):
        dp[1 << v][v] = 1
    for subset, row in enumerate(dp):
        for v, count in enumerate(row):
            if count:
                available = out[v] & ~subset
                while available:
                    bit = available & -available
                    available -= bit
                    dp[subset | bit][bit.bit_length() - 1] += count
    return sum(dp[-1])


if __name__ == '__main__':
    petersen = list(combinations(range(5), 2))
    assert check_neighborhoods(petersen, lambda a, b: set(a).isdisjoint(b)) == 81
    assert check_neighborhoods(list(range(50)), hoffman_edge) == 801
    witness = (1918, 1012, 1976, 130, 2024, 1544, 1452, 545, 1704, 1096, 138)
    assert hamiltonian_paths(witness) == 13963
    assert 3 ** 3 * 13963 == 377001
    print('Marked Petersen 81; marked Hoffman–Singleton 801; ordinary join 377001.')
