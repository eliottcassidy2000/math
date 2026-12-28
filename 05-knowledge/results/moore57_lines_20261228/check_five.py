"""The connected order and exact greedy inequalities for FIVE.md."""
from fractions import Fraction
from math import ceil

tree = [(1, 2), (1, 3), (3, 4), (1, 5), (5, 6), (6, 7)]
order = [7, 6, 5, 1, 3, 2, 4]
nbr = {v: set() for v in order}
for x, y in tree:
    nbr[x].add(y)
    nbr[y].add(x)
costs = []
for m in range(1, 7):
    prior = set(order[:m])
    v = order[m]
    (parent,) = prior & nbr[v]
    a = len(nbr[parent] & prior)
    f = sum(
        x != parent and x not in nbr[parent] and not nbr[parent] & nbr[x]
        for x in prior
    )
    b = 3 * (m - 1) + 2 * f + 2 * (v == 2)
    assert a <= b < 52
    assert v != 2 or {5, 7} <= prior
    costs.append((b, a))
print("Node order", order)
print("Forbidden and empty-gain branches", costs)
assert costs == [(0, 0), (3, 1), (6, 1), (11, 1), (16, 2), (19, 1)]


def first(c):
    return c + ceil(Fraction(224 - c, 28))


def step(c, b, a):
    return c + max(0, ceil(Fraction(2 * (212 - c) - 8 * (b - a), 52 - b)))


for c in range(224):
    assert first(c) <= first(c + 1) <= 224
    for b, a in costs:
        assert step(c, b, a) <= step(c + 1, b, a) <= 224

c = 0
for i, expected in enumerate([52, 91, 119, 139, 154], start=1):
    row = [first(c)]
    for b, a in costs:
        row.append(step(row[-1], b, a))
    c = row[-1]
    assert c == expected
    print("Probe", i, "covered at each node", row)
print("Remaining lines at most", 224 - c)
assert 224 - c < 72
assert 4 + (56 - 4) // 2 == 30
assert 53 - 3 * (4 + 2) - 6 > 0
