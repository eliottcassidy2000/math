"""Arithmetic and tree-shape checks for PROBE.md, standard library only."""
from functools import cache
from itertools import product
from math import prod


@cache
def trees(n):
    if n == 1:
        return ((),)
    pool = [(k, x) for k in range(1, n) for x in trees(k)]

    def choose(left, start):
        if left == 0:
            yield ()
        for i in range(start, len(pool)):
            k, x = pool[i]
            if k > left:
                break
            for tail in choose(left-k, i):
                yield (x,) + tail

    return tuple(choose(n-1, 0))


@cache
def determinant(t):
    children = [determinant(x) for x in t]
    cofactor = prod(a for a, _ in children)
    matched = sum(4*b*prod(c for j, (c, _) in enumerate(children) if j != i)
                  for i, (_, b) in enumerate(children))
    return cofactor-matched, cofactor


for n in range(5, 12):
    candidates = [t for t in trees(n) if len(t) >= 4]
    hits = [t for t in candidates if determinant(t)[0] % 71 == 0]
    print("Order, rooted shapes with >=4 children, 71 hits", n, len(candidates), len(hits))
    assert len(hits) == int(n == 11)
assert hits == [((), (), (), ((),), (((),), ((),)))]
assert determinant(hits[0]) == (1065, -99)
print("Determinant, center cofactor", *determinant(hits[0]))

nbr = [set() for i in range(11)]
for v, p in enumerate([0, 0, 0, 0, 4, 0, 6, 7, 6, 9], 1):
    nbr[v].add(p)
    nbr[p].add(v)
vec = [1, -2, -2, -2, -23, -25, -7, 19, 33, 19, 33]
assert all((vec[i] + 2*sum(vec[j] for j in nbr[i])) % 71 == 0 for i in range(11))
assert [54**2 % 71, 54*(2*62-14-56) % 71, (62-14)*(62-56) % 71] == [5, 5, -5*56 % 71]
assert (-5)*(-42) % 71 == -3 % 71
for t in range(-2, 3):
    assert ((t+2)*(t+1)*t*(t-1)*pow(24, -1, 71)) % 71 == int(t == 2)
for weights, target in [([-2, -2, -2, -23, -7], 35), ([-1, -2, -2, -2, -23], -30)]:
    witnesses = [x for x in product(range(-1, 2), repeat=5)
                 if (sum(i*j for i, j in zip(weights, x))-target) % 71 == 0]
    assert witnesses == [(1,)*5]
    print("Signed target, unique reading", target, witnesses[0])

placed = {0, 1, 2, 3, 4}
for v in [6, 7, 9, 8, 10, 5]:
    p, = nbr[v] & placed
    close = sum(i in nbr[p] or bool(nbr[p] & nbr[i]) for i in placed-{p})
    cost = (len(placed)-1)*5-2*close+1+2*7
    assert cost < 52
    print("Node, short distances, forbidden choices at most", v, close, cost)
    placed.add(v)
