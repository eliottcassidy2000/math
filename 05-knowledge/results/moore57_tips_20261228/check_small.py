"""Owner index families, the eight-point local example, and excess budgets."""
from collections import Counter
from itertools import combinations, permutations

pairs = list(permutations(range(4), 2))
maximal = []
for size in range(12, 0, -1):
    for family in combinations(pairs, size):
        if any(set(a).isdisjoint(b) for a, b in combinations(family, 2)):
            continue
        maximal.append(family)
    if maximal:
        break
assert size == 6 and len(maximal) == 8
star = sum(bool(set.intersection(*map(set, f))) for f in maximal)
assert star == 4
print("Largest intersecting directed family", size, "stars", star, "triangles", 8-star)

w = ["0000", "1111", "0122", "2012", "1202", "1023", "2103", "0213"]
agree = {(x, y): sum(a == b for a, b in zip(x, y)) for x, y in combinations(w, 2)}
assert [p for p in agree if agree[p] != 1] == [("0000", "1111")]
assert agree["0000", "1111"] == 0
print("Eight-point agreement counts", sorted(Counter(agree.values()).items()))

n, k, d, h = 2968, 208, 52, 53
e = (52*k + k*k - 52*16 - 51*k) - 7*d*k + 9*k + 12*(n-h-k)
assert e == 1284 and e//52 == 24
assert 4*5+23 < 51
print("Excess ceiling", e, "minimum group at most", e//52)
bounds = {(b, m): 52*b + (41-b)*(60-b-m) - 11*b + max(0, 2*m-24)*(58-2*b)
          for b in range(8, 25) for m in range((b+3)//4, b+1)}
assert min(bounds.values()) == 1392 > e
print("Minimum contradiction in 15-point variant", min(bounds.values()),
      "profiles", [p for p, v in bounds.items() if v == min(bounds.values())])
