from itertools import combinations, permutations, product
from collections import Counter


def make(n, edges):
    g = {(i, h): set() for i in range(4) for h in range(n)}

    def edge(x, y):
        g[x].add(y)
        g[y].add(x)

    for i, j in combinations(range(4), 2):
        for h in range(n):
            edge((i, h), (j, edges[i, j][h]))
    return g


def lift(H):
    g = {}
    c = {}

    def edge(u, v):
        g.setdefault(u, set()).add(v)
        g.setdefault(v, set()).add(u)

    for x in H:
        for y in H[x]:
            if x > y:
                continue
            i, j = x[0], y[0]
            a, b = sorted(set(range(4)) - {i, j})
            p = (i, j, a, b)
            eps = sum(x > y for x, y in combinations(p, 2)) % 2
            for s in [0, 1]:
                r = x, y, s
                c[x, s] = i
                c[y, 1 - s] = j
                c[r] = [a, b][s ^ eps]
                edge((x, s), r)
                edge((y, 1 - s), r)
                edge(r, (x, y, 1 - s))
    return g, c


def sq(g):
    return {x: (g[x] | set.union(*(g[y] for y in g[x]))) - {x} for x in g}


def recover(g):
    L = sq(g)
    x = next(iter(g))
    U = []
    for ns in combinations(L[x], 3):
        if any(v not in L[u] for u, v in combinations(ns, 2)):
            continue
        h = {x: set(ns)}
        q = [x]
        ok = True
        while ok and q:
            u = q.pop()
            for v in h[u]:
                nv = ((L[u] & L[v]) - h[u]) | {u}
                if len(nv) != 3 or v in h and h[v] != nv:
                    ok = False
                    break
                if v not in h:
                    h[v] = nv
                    q.append(v)
        if ok and sq(h) == L:
            U.append(h)
    return U


def labels_ok(g, c):
    return all({c[u]} | {c[v] for v in g[u]} == set(range(4)) for u in g)


def profile(g):
    L = sq(g)
    return Counter(sum(len(L[x] & L[y]) == 4 for y in L[x]) for x in g)


def base_group(g, c):
    m = {i: [x for x in g if c[x] == i] for i in range(4)}

    def follow(i, j):
        return [next(iter(g[x] & set(m[j]))) for x in m[i]]

    for j in range(1, 4):
        m[j] = follow(0, j)
    gens = [
        tuple(m[j].index(u) for u in follow(i, j))
        for i, j in combinations(range(1, 4), 2)
    ]
    S = set(gens)
    while True:
        A = S | {tuple(x[i] for i in y) for x in S for y in gens}
        if len(A) == len(S):
            break
        S = A
    assert len(S) == 60 and all(
        sum(i > j for i, j in combinations(a, 2)) % 2 == 0 for a in S
    )
    return len(S)


for n in [1, 2, 3, 4, 5, 10]:
    H = make(
        n,
        {
            (i, j): [(t + int((i, j) == (1, 2))) % n for t in range(n)]
            for i, j in combinations(range(4), 2)
        },
    )
    g, c = lift(H)
    assert labels_ok(g, c) and all(len(z) == 9 for z in sq(g).values())
    U = recover(g)
    assert len(U) == 2 and all(labels_ok(h, c) for h in U)
    assert profile(g) == {5: 12 * n, 6: 8 * n}
    if n == 1:
        L = sq(g)
        C = Counter((len(u), len(v), len(L[u] & L[v])) for u in g for v in L[u] - g[u])
        print(
            "Ordered distance-two pairs by S=2, R=3 and common count", sorted(C.items())
        )
        assert C == {(2, 2, 2): 24, (3, 3, 3): 48, (2, 3, 4): 24, (3, 2, 4): 24}
        print("Five-sheet base transport order", base_group(g, c))
    print(
        "quotient sheets",
        n,
        "vertices",
        len(g),
        "roots",
        len(U),
        "profile",
        sorted(profile(g).items()),
    )
from check_six import chart, tuples

m = chart()
rows = tuples(m)
slots = list(product(range(4), range(8, 64)))
L = {u: {v for v in slots if v[0] != u[0]} for u in slots}
for row in rows:
    for a, b in permutations(enumerate(row), 2):
        L[a].remove(b)
D = {(i, x): {(j, m[i, j][x - 8]) for j in range(4) if j != i} for i, x in slots}
assert sq(D) == L
assert {x: {y for y in L[x] if len(L[x] & L[y]) == 4} for x in slots} == D
print("Reconstructed 336 internal edges from the missing pairs.")
