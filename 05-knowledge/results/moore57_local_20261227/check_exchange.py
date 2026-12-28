"""Integer and mod-71 checks of the local exchange argument, standard library."""
from functools import cache
from itertools import product
from math import prod


@cache
def shapes(n):
    """Nonplane rooted trees by multisets of rooted subtrees."""
    if n == 1:
        return ((),)
    pool = [(k, t) for k in range(1, n) for t in shapes(k)]

    def bags(left, first):
        if left == 0:
            yield ()
        for i in range(first, len(pool)):
            k, t = pool[i]
            if k > left:
                break
            for tail in bags(left-k, i):
                yield (t,) + tail
    return tuple(bags(n-1, 0))


def build(t):
    adj = [[]]

    def grow(u, tree):
        for branch in tree:
            v = len(adj)
            adj.append([u])
            adj[u].append(v)
            grow(v, branch)
    grow(0, t)
    return adj


def unrooted(adj):
    def form(u, parent):
        return tuple(sorted(form(v, u) for v in adj[u] if v != parent))
    return min(form(i, -1) for i in range(len(adj)))


def det(adj, it, v=0, prev=-1):
    sub = [(next(it), det(adj, it, u, v)) for u in adj[v] if u != prev]
    deleted = prod(d for _, (d, _) in sub)
    used = sum(w*w*c*prod(d for j, (_, (d, _)) in enumerate(sub) if j != i)
               for i, (w, (_, c)) in enumerate(sub))
    return deleted-used, deleted


# Center 0. Arms (1), (2,3), (4,5,6).
tree = [[1, 2, 4], [0], [0, 3], [2], [0, 5], [4, 6], [5]]
w = [21, -42, 14, -28, -18, -12, 24]
Bw = [w[i]+2*sum(w[j] for j in row) for i, row in enumerate(tree)]
assert Bw == [-71, 0, 0, 0, 0, 0, 0]
assert det(tree, iter([2]*6)) == (-71, 21)
print("Weighted E7, determinant and center cofactor", -71, 21)
print("E7 vector", w, "image", Bw)
print("Order, tree shapes, absolute weight assignments, 71-only singular")
for n in range(1, 8):
    reps = {unrooted(build(t)) for t in shapes(n)}
    hits = 0
    for rep in reps:
        adj = build(rep)
        for weights in product((1, 2), repeat=n-1):
            z, _ = det(adj, iter(weights))
            if z and z % 71 == 0:
                hits += 1
                assert z == -71 and n == 7 and rep == unrooted(tree)
                assert all(x == 2 for x in weights)
    print(n, len(reps), len(reps)*2**(n-1), hits)
    assert hits == int(n == 7)

for x, y, u in ((7, 9, 14), (-8, -8, 56)):
    assert (17*x+16-15*y) % 71 == (54*x+62-u) % 71 == 0
    assert (u*u+u+3) % 71 == 0
for a in (0, 1, 2):
    mat = -71+(4-a*a)*21
    assert (mat % 71 == 0) == (a == 2)
    print("Short arm strength, E7 determinant", a, mat)
for a in range(-2, 3):
    assert ((1-a*a) % 71 == 0) == (abs(a) == 1)
for h in range(55):
    for j in range(h+1, 56):
        # Probes with pairs (0,t), t=1...55, reconstruct a two-element set.
        code = [(0 in (h, j)) ^ (t in (h, j)) for t in range(1, 56)]
        positive = {t for t, hit in enumerate(code, 1) if hit}
        decoded = positive if len(positive) == 2 else set(range(56))-positive
        assert decoded == {h, j}
print("All 1540 possible unordered images decoded")
bad = [2+2*4+3*4, 3+4*4+5*4, 4+6*4]
assert max(bad) < 53
print("Choices left in common-spine steps", [53-x for x in bad])
print("Pairs of trees suffice", 55*52)
