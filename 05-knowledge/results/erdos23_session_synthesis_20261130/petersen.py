"""Exact prefix-pair certificates for every weighted Petersen blow-up (NumPy)."""
from itertools import combinations, permutations
import json
from pathlib import Path
import numpy as np


PAIRS = list(combinations(range(5), 2))
EDGES = [(i, j) for i, j in combinations(range(10), 2)
         if set(PAIRS[i]).isdisjoint(PAIRS[j])]
GROUP = [tuple(PAIRS.index(tuple(sorted((p[a], p[b])))) for a, b in PAIRS)
         for p in permutations(range(5))]
SLICES = np.triu_indices(10)
I, J = SLICES
TARGET = 10 * (I + 1) * (J + 1)


def flags(prefix, remaining, stabilizer):
    if not remaining:
        yield prefix
        return
    for v in sorted(remaining):
        if v == min(g[v] for g in stabilizer):
            yield from flags(prefix + (v,), remaining - {v},
                             [g for g in stabilizer if g[v] == v])


def losses(distributions):
    """Unnormalized integer losses on edges and the common mass for each cut mix."""
    matrix, masses = [], []
    for distribution in distributions:
        assert all(0 <= mask < 512 and 0 < w <= 8500 for mask, w in distribution)
        mass = sum(w for _, w in distribution)
        assert 0 < mass <= 8500
        matrix.append([sum(w for mask, w in distribution
                           if ((mask >> u) ^ (mask >> v)) & 1 == 0)
                       for u, v in EDGES])
        masses.append(mass)
    return np.array(matrix, dtype=np.int64).T.copy(), np.array(masses, dtype=np.int64)


def main():
    assert len(EDGES) == 15 and len(set(GROUP)) == 120
    files = Path(__file__).with_name('petersen_mixtures.json')
    mixed = losses(json.loads(files.read_text()))
    direct = losses([[(m, 1)] for m in range(512)])
    # Removing an edgewise dominated cut improves every prefix constraint.
    a, masses = direct
    keep = [j for j in range(a.shape[1])
            if not np.any((a <= a[:, j, None]).all(0) & (a < a[:, j, None]).any(0))]
    direct = a[:, keep], masses[keep]
    assert len(keep) == 135
    left = np.array([edge[0] for edge in EDGES])
    right = np.array([edge[1] for edge in EDGES])
    singles = cases = 0
    for order in flags((), set(range(10)), GROUP):
        # membership[k,j] = the j-th named vertex is in the first k+1 positions.
        position = np.argsort(order)
        membership = position[None, :] <= np.arange(10)[:, None]
        u, v = membership[:, left].astype('int64'), membership[:, right].astype('int64')
        count = u[I] * v[J] + u[J] * v[I]
        five = set(order[:5])
        neighbors = [sum(v in e and e[0] in five and e[1] in five for e in EDGES)
                     for v in five]
        exceptional = all(d == 2 for d in neighbors)
        target = TARGET - ((I == J) & ~((I == 4) & exceptional)) * (I + 1)**2
        for index, (patterns, masses) in enumerate((direct, mixed)):
            if ((125 * (count @ patterns) <= target[:, None] * masses).all(0)).any():
                singles += index == 0
                break
        else:
            raise AssertionError(f'uncertified order {order}')
        cases += 1
    assert cases == 30240 and singles == 17056
    print(f'{cases} flags, {singles} one-cut certificates, {cases-singles} mixed.')
    print(f'{mixed[0].shape[1]} listed mixtures, largest integer denominator {max(mixed[1])}.')


if __name__ == '__main__':
    main()
