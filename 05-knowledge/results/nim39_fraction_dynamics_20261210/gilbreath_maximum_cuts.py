"""Sample just the first row of each attained maximum >=3, then find one odd.
Run python3 -B gilbreath_maximum_cuts.py in this directory. Requires NumPy.
"""
import numpy as np
from math import isqrt


def initial_gaps(n):
    limit = 22*n+100
    sieve = np.ones(limit//2, dtype=bool)
    sieve[0] = False
    for d in range(3,isqrt(limit)+1,2):
        if sieve[d//2]:
            sieve[d*d//2::d] = False
    ranks = np.flatnonzero(sieve)[:n+1]
    assert len(ranks) == n+1 and ranks[0] == 1
    return np.diff(ranks).astype(np.int32)


def newton_life(bits):
    """Maximum survival time plus one of a nonzero binary interval."""
    bits = bits.copy()
    p = 1
    while p < len(bits):
        for i in range(p,len(bits)):
            if i & p:
                bits[i] ^= bits[i-p]
        p <<= 1
    return int(np.flatnonzero(bits)[-1])+1


def maximum_info(row,h):
    longest = life = 0
    end = -1
    for i in np.flatnonzero(row == h):
        if i < end:
            continue
        left = end = int(i)
        while left and row[left-1] in (0,h):
            left -= 1
        while end < len(row) and row[end] in (0,h):
            end += 1
        longest = max(longest,end-left)
        life = max(life,newton_life((row[left:end] == h).astype(np.int8)))
    return longest,life


def evaluate(row):
    n, t = len(row), 0
    phases = []
    while (h := int(row.max())) >= 3:
        length, life = maximum_info(row,h)
        phases.append((t,h,length,life))
        for _ in range(life):
            assert row[0] <= 1
            row = np.abs(np.diff(row))
            t += 1
        assert len(row) and row.max() < h
    j = int(np.flatnonzero(row & 1)[0])
    for _ in range(j):
        assert row[0] <= 1
        row = np.abs(np.diff(row))
    assert row[0] == 1 and row.max() <= 2
    peak = max(phases,key=lambda p:p[1]*p[2]**5)
    print(n,len(phases),sum(p[2] for p in phases),t,j,t+j,peak,flush=True)


if __name__ == "__main__":
    for width in range(1,11):
        for word in range(1,1<<width):
            bits = np.array([(word>>i)&1 for i in range(width)])
            k = newton_life(bits)
            for _ in range(k-1):
                bits = np.abs(np.diff(bits))
            assert bits.any() and not np.diff(bits).any()
    g = initial_gaps(1<<21)
    print("N phases sumL T first_odd wall_start (row,h,L,life)_max_hL^5")
    for power in (8,10,12,14,16,18,20,21):
        evaluate(g[:1<<power])
