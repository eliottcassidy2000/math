"""Small exact checks for ROOTS.md. No graph of degree 57 is assumed."""
from itertools import combinations, permutations, product

p = 71
inv = lambda a: pow(a, -1, p)
for x in range(p):
    y = (17*x+16)*inv(15) % p
    u = (54*x+62) % p
    assert u == (7-15*y) % p
    assert (u*u+u+3-54**2*(x*x+x-56)) % p == 0
    assert (u-56)*inv(14-56) % p == (x+8)*inv(15) % p
    assert (u-14)*inv(56-14) % p == (7-x)*inv(15) % p
    if (u*u+u+3) % p == 0:
        print("X Y U", x, y, u)
alphabet = set(range(p)) - {q*pow(57, j, p) % p for q in [1, 7, 21] for j in range(5)}
assert len(alphabet) == 56 and sum(alphabet) % p == 0
print("Distinct star labels", len(alphabet), "sum mod 71", sum(alphabet) % p)
counts = [c for c in product(range(7), repeat=6)
          if sum(c) <= 6 and sum(x << i for i, x in enumerate(c)) % p == 63]
exact = [c for c in counts if sum(x << i for i, x in enumerate(c)) == 63]
assert exact == [(1,)*6] and len(counts) > 1
print("Six or fewer hits giving 63 mod 71", counts)
print("After the integer lift", exact)
print("Largest interior degree q with q^2 < 2(57-q)",
      max(q for q in range(57) if q*q < 2*(57-q)))

n, gap = 57*55, 209
def loss(edges, common=gap):
    lower = 113*n - 2*57*56 + 4*edges
    r = next(z for z in range(gap, n+1, 2) if 225*z >= lower)
    # Increasing r by two increases the ratio 71^(r-q)/15^(r-common).
    q = next(z for z in range(gap, r+1, 2) if p**(r-z) <= 15**(r-common))
    return r, q, (q+gap)//2, (q-gap)//2

assert loss(0) == (1547, 697, 453, 244)
print("shared edges | real rank, field rank, losses from 14 and 56")
for shared in [0, 56, 56*56, 218*56]:
    print(shared, loss(shared))
aligned = loss(218*56, gap+2*220)
assert aligned == (1765, 1057, 633, 424)
print("With four common stars and 649 fixed sign dimensions", aligned)
print("Pure exterior losses", aligned[2]-220, aligned[3]-220)


def small_graph(d, tables):
    """Rooted matching model of order d^2+1. Tree vertices first."""
    adj = [set() for _ in range(d*d+1)]
    def link(x, y):
        adj[x].add(y)
        adj[y].add(x)
    def leaf(i, u):
        return d+1+i*(d-1)+u
    for i in range(d):
        link(0, i+1)
        for u in range(d-1):
            link(i+1, leaf(i, u))
    for (i, j), pi in zip(combinations(range(d), 2), tables):
        for u, v in enumerate(pi):
            link(leaf(i, u), leaf(j, v))
    return adj


def bad_rows(adj):
    return {i for i, row in enumerate(adj)
            if any(len(row & adj[j]) + (j in row) != 1
                   for j in range(len(adj)) if i != j)}


def examples():
    # Test the support inequality and the need for route checks at smaller d.
    for d in [2, 3, 4]:
        # Gauge every matching incident to branch zero to the identity.
        n = d-1
        good = total = 0
        for tail in product(permutations(range(n)), repeat=n*(n-1)//2):
            G = small_graph(d, [range(n)]*n + list(tail))
            B = bad_rows(G)
            total += 1
            if B:
                q = max(len(G[x] & B) for x in B)
                assert q*q >= 2*(d-q)
            else:
                good += 1
        print("Anchored assignments d, total, Moore", d, total, good)
        assert good == (d in [2, 3])


examples()
