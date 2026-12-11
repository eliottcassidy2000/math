"""Enclose the best slope-transfer factor using actual four-corner weights."""
import argparse
import subprocess
import tempfile
from fractions import Fraction
from math import log2
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigs


def linear_weights(counts, successors):
    """Howard iteration chooses a vector; downstream proof uses only integers."""
    size = len(counts)
    v = np.ones(size)
    states = np.arange(size)
    row_ids = np.broadcast_to(states[:, None], successors.shape)
    for _ in range(30):
        totals = np.einsum('sbm,sm->sb', counts, v[successors])
        best = totals.argmax(axis=1)
        ratios = totals[states, best] / v
        if ratios.max() / ratios.min() <= 1 + 1e-11:
            break
        matrix = coo_matrix((counts[states, best].astype(float).ravel(),
                             (row_ids.ravel(), successors.ravel())),
                            shape=(size, size)).tocsr()
        if size <= 3:
            values, vectors = np.linalg.eig(matrix.toarray())
            v = abs(vectors[:, np.argmax(values.real)].real)
        else:
            _, vectors = eigs(matrix, k=1, sigma=ratios.max()*(1+1e-8), v0=np.ones(size))
            v = abs(vectors[:, 0].real)
        v /= v.max()
    return v


def certificate(h, rows_path, binary, verify_small=False):
    n = 1 << h
    rows = np.loadtxt(rows_path, dtype=np.int64, ndmin=2)
    size = n // 8
    assert rows.shape == (size*n//4, h+3)
    rows = rows.reshape(size, n//4, h+3)
    slopes = np.arange(1, n//4, 2)
    assert np.all(rows[:, :, 0] == slopes[:, None])
    assert np.all(rows[:, :, 1] == np.arange(n//4)[None, :])
    counts = np.ascontiguousarray(rows[:, :, 2:])
    assert np.all(counts >= 0)
    residues = (slopes[:, None]*np.array([3**j for j in range(h+1)])) % (n//2)
    nexts = np.minimum(residues, (-residues) % (n//2)) // 2
    weights = np.rint(100000*linear_weights(counts, nexts)**.25).astype(np.int64)
    if verify_small:
        weights = np.arange(1, size+1, dtype=np.int64)
    assert all(0 < int(x) <= 100000 for x in weights)
    for turn in range(1 if verify_small else 2):
        sums, found, skipped, offsets, total_rows = evaluate(
            h, weights, slopes, nexts, counts, binary, verify_small)
        powers = [int(w)**4 for w in weights]
        denominators = [n**3*w for w in powers]
        upper = max(Fraction(max(v, u), norm)
                    for v, u, norm in zip(found, skipped, denominators))
        lower = min(Fraction(v, norm) for v, norm in zip(found, denominators))
        linear = max(Fraction(x, y) for x, y in zip(sums, denominators))
        print(f'width={h} round={turn+1} exact_rows={total_rows} total_rows={size*n//4}')
        for name, rate in [('AM upper', linear), ('corner upper', upper), ('corner lower', lower)]:
            print(f'{name}: {rate} exponent={-log2(float(rate))/h:.12f}', flush=True)
        if not verify_small and turn == 0:
            # Linearize log transfer at one winning offset per state to choose new weights.
            active = counts[np.arange(size), offsets].astype(float)
            state_powers = weights.astype(float)**4
            transition = active*state_powers[nexts]
            transition /= transition.sum(axis=1)[:, None]
            linearization = np.eye(size+1)
            linearization[:size, size] = 1
            linearization[size] = 0
            linearization[size, 0] = 1
            for state in range(size):
                np.add.at(linearization[state], nexts[state], -transition[state])
            rhs = np.log(np.array([v/norm for v, norm in zip(found, denominators)]))
            correction = np.linalg.solve(linearization, np.append(rhs, 0))[:size]
            refined = weights*np.exp(correction/4)
            weights = np.maximum(1, np.rint(100000*refined/refined.max())).astype(np.int64)


def evaluate(h, weights, slopes, nexts, counts, binary, verify_small):
    powers = np.array([int(v)**4 for v in weights], dtype=object)
    size, n = len(weights), 1 << h
    excluded = [0]*size
    weighted = [0]*size
    winning_offsets = np.zeros(size, dtype=np.intp)
    requests = {}
    sum_upper = []
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'selected.txt'
        with path.open('w') as file:
            for s, a in enumerate(slopes):
                assigned = weights[nexts[s]]
                arithmetic = counts[s] @ powers[nexts[s]]
                sum_upper.append(max(arithmetic))
                for b, bound in enumerate(arithmetic):
                    if not verify_small and 1000*bound < 989*sum_upper[-1]:
                        excluded[s] = max(excluded[s], bound)
                    else:
                        print(a, b, *assigned, file=file)
                        requests[int(a), b] = bound
        total_rows = len(requests)
        result = subprocess.run([binary, '--weighted', str(h), str(path)],
                                text=True, capture_output=True, check=True)
        for line in result.stdout.splitlines():
            a, b, exact = map(int, line.split())
            assert 0 < exact <= requests.pop((a, b))
            if verify_small:
                assert exact == brute(h, a, b, weights[nexts[a//2]])
            if exact > weighted[a//2]:
                weighted[a//2] = exact
                winning_offsets[a//2] = b
        assert not requests
    return sum_upper, weighted, excluded, winning_offsets, total_rows

def brute(h, a, b, weights):
    """Independent definition on every ordered triple at very small widths."""
    n = 1 << h
    section = []
    for x in range(n):
        value, parity = a*x+b, 0
        for j in range(h):
            parity |= (value % 2) << j
            value = (3*value+1)//2 if value % 2 else value//2
        section.append(parity)
    w = [int(weights[x.bit_count()]) for x in section]
    return sum(w[x]*w[y]*w[z]*w[x^y^z]
               for x in range(n) for y in range(n) for z in range(n)
               if section[x]^section[y]^section[z]^section[x^y^z] == 0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('width', type=int, choices=range(3, 14))
    parser.add_argument('rows')
    parser.add_argument('binary')
    parser.add_argument('--verify-small', action='store_true')
    args = parser.parse_args()
    if args.verify_small and args.width > 5:
        parser.error('full triple replay is supported through width five')
    certificate(args.width, args.rows, args.binary, args.verify_small)
