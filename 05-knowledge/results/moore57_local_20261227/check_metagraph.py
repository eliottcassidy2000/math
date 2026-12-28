"""Directed pentagon factorizations. No Hamiltonian-path totals are computed."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial

V = range(5)
edge = lambda x, y: tuple(sorted((x, y)))
edges = lambda tri: frozenset(combinations(tri, 2))
tris = list(combinations(V, 3))
rim = {(x, (x+1) % 5) for x in V}
diag = [(x, (x+2) % 5) for x in V]
rim_pairs = frozenset(edge(*e) for e in rim)
factorizations = [w for w in product(tris, repeat=3)
                  if edges(w[0]) ^ edges(w[1]) ^ edges(w[2]) == rim_pairs]
assert len(factorizations) == 30
assert len({frozenset(w) for w in factorizations}) == 5


def legal(w, initial):
    arcs = initial.copy()
    for tri in w:
        local = {(x, y) for x, y in arcs if x in tri and y in tri}
        if len({x for x, y in local}) != 3:
            return False
        arcs.difference_update(local)
        arcs.update((y, x) for x, y in local)
    assert arcs == (initial-rim) | {(y, x) for x, y in rim}
    return True


def neighbors(w, v):
    # Two adjacent transitions replaced by another pair with the same net flip.
    return w != v and (w[0] == v[0] or w[2] == v[2])


lengths = Counter()
for b in product(range(2), repeat=5):
    D = rim | {e if b[i] else e[::-1] for i, e in enumerate(diag)}
    W = [w for w in factorizations if legal(w, D)]
    k = sum(b[i] == b[(i+2) % 5] for i in V)
    assert len(W) == 5+k
    assert len({frozenset(w) for w in W}) == 5
    neighbors_of = {w: {u for u in W if neighbors(w, u)} for w in W}
    assert all(len(z) == 2 for z in neighbors_of.values())
    reached = {W[0]}
    for _ in W:
        reached |= {v for w in reached for v in neighbors_of[w]}
    assert reached == set(W)
    lengths[len(W)] += 1
print("Legal schedule cycle lengths and number of chord assignments", sorted(lengths.items()))
assert lengths == {6: 10, 8: 20, 10: 2}


# Independent comparison of the flip weights and spanning-tree transport.
# Each edge reverses one comparison. No tiling or Hamiltonian path is generated.
def channels(n):
    pairs = list(combinations(range(n), 2))
    full = (1 << len(pairs))-1
    node = {}
    weights = {}
    for x in range(1 << len(pairs)):
        if x in node:
            continue
        orb = set()
        for perm in permutations(range(n)):
            y = 0
            for i, (u, v) in enumerate(pairs):
                a, b = perm[u], perm[v]
                j = pairs.index(edge(a, b))
                y |= (((x >> i) & 1) ^ (a > b)) << j
            orb.update((y, y ^ full))
        weights[x] = len(orb)
        node.update(dict.fromkeys(orb, x))
    g = {x: Counter(node[x ^ (1 << j)] for j in range(len(pairs))) for x in weights}
    assert weights[0] == factorial(n)
    for x in g:
        for y in g[x]:
            assert weights[x]*g[x][y] == weights[y]*g[y][x]
    print("Merged one-comparison graph order, nodes, nonloop pairs", n,
          len(g), sum(x < y for x in g for y in g[x]))


for n in range(3, 7):
    channels(n)

