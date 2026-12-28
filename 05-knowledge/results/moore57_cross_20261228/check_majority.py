"""Charge identities on 395010 quartets of a scalar control, not a Moore graph."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb

# All triangle transposition counts 26. Each base pair carries a symmetric
# residual row sum of four. Give consecutive pairs weight four, with a
# triangle of weight two on the three remaining labels.
v = tuple(range(57))
counts = {}
for a, b in combinations(v, 2):
    labels = [c for c in v if c not in (a, b)]
    for i in range(0, 52, 2):
        c, d = labels[i:i+2]
        counts[a, b, c, d] = 4
    for c, d in combinations(labels[52:], 2):
        counts[a, b, c, d] = 2

mass = Counter()
paid = Counter()
high = low = 0
for q in combinations(v, 4):
    sides = list(combinations(q, 3))
    face = [0]*4
    h = 104
    for i, j in combinations(range(4), 2):
        a, b = [x for x in q if x != q[i] and x != q[j]]
        c = counts.get((a, b, q[i], q[j]), 0)
        face[3-i] += c
        face[3-j] += c
        h += c
    assert 2*(h-112) == sum(face)-16
    for t, val in zip(sides, face):
        mass[t] += val
    if h > 112:
        paid[sides[face.index(max(face))]] += 1
        assert max(face) > 4
        high += 1
    else:
        low += 1

assert len(mass) == comb(57, 3) and set(mass.values()) == {12}
assert high and max(paid.values()) <= 2 and low + high == comb(57, 4)
print("scalar example only, quartets", low+high, "above 112", high,
      "maximum charges", max(paid.values()))
assert comb(57, 4) - 2*comb(57, 3) - comb(57, 2) == 334894
lower = 1 - Fraction(21, comb(54, 4))*(Fraction(2*comb(54, 3), 4) + comb(57, 2))
assert lower == Fraction(2477, 35139)
print("simultaneous lower bound", 334894, "schedule probability at least", lower)
