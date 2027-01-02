"""Counts for visible alternating cycles, including all possible row budgets."""
from itertools import permutations
from collections import Counter
from math import comb, ceil


def lengths(p):
    used = set()
    out = []
    for a in range(6):
        if a in used:
            continue
        start = len(used)
        while a not in used:
            used.add(a)
            a = p[a]
        out.append(len(used) - start)
    return tuple(sorted(out))


types = Counter(lengths(p) for p in permutations(range(6))
                if all(i != j for i, j in enumerate(p)) and len(lengths(p)) % 2 == 0)
print("Even derangements", sorted(types.items()))
assert types == {(2, 4): 90, (3, 3): 40}
assert min(comb(k, 2)+comb(5-k, 2) for k in range(6)) == 4
assert min(comb(k, 2)+comb(4-k, 2) for k in range(5)) == 2
n = 2968
rows = []
for u in range(36):
    for x in range(211-6*u):
        for m in range(u, 234):
            if 460*m > 36*n-11*x-116*u+680:
                continue
            visible = n-x-m
            failures = 12*(m-u)
            rows.append((visible-failures//2, x, m, u))
print("Relaxed budgets", len(rows))
best, x, m, u = min(rows)
assert best == 1162
print("Centers, five-loss sites, unchanged, untouched", best, x, m, u)
print("Branches, cycles, cycles among erased coordinates", ceil(best/56), 8*best, 4*best)
assert best > 20*56 and 8*best == 9296 and 4*best == 4648
