"""Reproduce Q_m for the paired 3-cycle seam, through n=m+6=11."""
from itertools import combinations
from fractions import Fraction
from math import factorial

def count(m):
    n = m + 2
    edges = list(combinations(range(n), 2))[1:]
    # Only these subsets can be modules: both marks in, or both out.
    masks = [
        (s, tuple(i for i in range(n) if not (s >> i) & 1))
        for s in range(1, (1 << n) - 1)
        if s & (s - 1) and s & 3 in (0, 3)
    ]
    z = 0
    rows = [0] * n
    for b in range(1 << len(edges)):
        if b:
            k = (b & -b).bit_length() - 1
            i, j = edges[k]
            # Consecutive Gray codes flip exactly one edge.
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
        else:
            for i, j in edges:
                rows[j] |= 1 << i
        for s, outside in masks:
            if all(rows[i] & s in (0, s) for i in outside):
                break
        else:
            z += 1
    return z

if __name__ == "__main__":
    expected = [1, 2, 12, 216, 8400, 648480]
    for m, want in enumerate(expected):
        got = count(m)
        assert got == want, (m, got, want)
        fixed = 24 * got if m else 12
        print(m + 6, got, fixed, Fraction(fixed, 18 * factorial(m)))
