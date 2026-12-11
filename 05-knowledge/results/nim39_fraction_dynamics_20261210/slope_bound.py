"""Certify a positive-vector upper bound for all Collatz sections, grouped by slope."""
import argparse
from fractions import Fraction
from math import log2

import numpy as np


def certificate(depth, filename):
    n = 1 << depth
    size = n // 8
    rows = np.loadtxt(filename, dtype=np.int64, ndmin=2)
    assert rows.shape == (n*n//32, depth+3)
    rows = rows.reshape(size, n//4, depth+3)
    assert np.all(rows[:,:,0] == np.arange(1,n//4,2)[:,None])
    assert np.all(rows[:,:,1] == np.arange(n//4)[None,:])
    counts = np.ascontiguousarray(rows[:,:,2:])
    assert np.all(counts >= 0)
    next_state = np.empty((size, depth+1), dtype=np.intp)
    for state in range(size):
        a = 2*state+1
        for m in range(depth+1):
            x = a * pow(3,m,n//2) % (n//2)
            next_state[state,m] = min(x,n//2-x)//2

    def apply(weights):
        local = weights[next_state]
        return np.einsum('sbm,sm->sb',counts,local).max(axis=1)

    # Floating point only chooses the vector. The final inequality is over integers.
    weights = np.ones(size)
    for _ in range(100):
        update = apply(weights)
        update = update / update.max()
        if np.max(abs(update-weights)) < 1e-12:
            weights = update
            break
        weights = update
    scale = min(100_000_000, (2**63-1) // int(counts.sum(axis=2).max()))
    integral = np.maximum(1,np.rint(scale*weights)).astype(np.int64)
    assert int(integral.max()) * int(counts.sum(axis=2).max()) < 2**63
    numerator = apply(integral)
    bound = max(Fraction(int(v), n**3*int(w)) for v,w in zip(numerator,integral))
    scalar = Fraction(int(counts.sum(axis=2).max()),n**3)
    print(f'h={depth} states={size} scalar={scalar} slope_bound={bound} '
          f'exponent={-log2(float(bound))/depth:.12f}')
    return bound


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('depth', type=int)
    parser.add_argument('file')
    args = parser.parse_args()
    certificate(args.depth,args.file)
