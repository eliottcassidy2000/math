"""Build the 218 undirected matchings of the four selected branches."""

from functools import cache


def mul(a, b):
    z = 0
    while b:
        if b & 1:
            z ^= a
        a = (a << 1) ^ (11 if a & 4 else 0)
        b >>= 1
    return z


def inv(a):
    return next(i for i in range(1, 8) if mul(a, i) == 1)


def phi(x):
    a, b = divmod(x, 8)
    return 8 * mul(a, a) + mul(b, b)


@cache
def prod(x, y):
    a, b = divmod(x, 8)
    c, d = divmod(y, 8)
    return 8 * mul(a, c) + (mul(a, d) ^ b)


@cache
def rev(x):
    a, b = divmod(x, 8)
    return 8 * inv(a) + mul(inv(a), b)


def dif(x, y):
    return prod(rev(x), y)


P = 3
Q = mul(P, P)
R = mul(Q, Q)
X = [x for x in range(8, 64) if x not in (8, 8 + P, 8 + R)]
Y = [x for x in range(8, 64) if x not in (8, 8 + P, 8 + (Q ^ R))]
p = [
    18,
    9,
    17,
    6,
    8,
    19,
    16,
    45,
    52,
    1,
    23,
    31,
    49,
    29,
    7,
    20,
    35,
    33,
    22,
    43,
    48,
    39,
    14,
    42,
    40,
    37,
    15,
    10,
    41,
    44,
    21,
    3,
    27,
    24,
    28,
    46,
    25,
    0,
    50,
    11,
    32,
    2,
    26,
    34,
    12,
    30,
    4,
    47,
    36,
    51,
    13,
    38,
    5,
]
pi = {X[x]: X[p[i // 3 * 3 + (i + 1) % 3 if i < 51 else i]] for i, x in enumerate(p)}
assert sorted(p) == list(range(53))
assert sorted(dif(x, phi(pi[x])) for x in X) == Y
G = range(8, 64)
rows = [(8, x, phi(pi[x]), phi(phi(pi[pi[x]]))) for x in X]
import itertools as it

E = list(it.combinations(range(4), 2))
g = {(i, j): 8 for i, j in it.permutations(range(4), 2)}
for i, j, d in [(1, 2, P), (2, 3, Q), (3, 1, R)]:
    g[i, j] = g[j, i] = 8 + d
for i, j in E:
    v = (
        [g[i, j]]
        + [prod(g[i, k], g[k, j]) for k in range(4) if k not in (i, j)]
        + [dif(a[i], a[j]) for a in rows]
    )

    assert sorted(v) == list(G)


def gen(S):
    A = {8}
    while True:
        u = A | {prod(x, y) for x in A for y in S}
        if u == A:
            return u
        A = u


from collections import Counter

b = []
for i, j in it.combinations(range(53), 2):
    K = gen([prod(x, rev(y)) for x, y in zip(rows[i], rows[j])])
    if len(K) < 56:
        b.append((i, j, len(K), K))


def u(x):
    t = 1
    for k in range(7):
        if t == x // 8:
            return k
        t = mul(t, 2)


def U(x):
    return tuple(map(u, x[1:]))


seven = [(i, j) for i, j, k, K in b if k == 7]
banks = [es for es in it.combinations(seven, 9) if len(set(sum(es, ()))) == 18]


def chart(trade_list=()):
    # A key (i,j) stores the images of slots 8,...,63. Exterior t has index t+4.
    m = {(i, j): [prod(x, a) for x in G] for (i, j), a in g.items()}
    for t, z in enumerate(rows):
        for j, a in enumerate(z):
            m[4 + t, j] = [prod(x, a) for x in G]
    used = set()
    for s, t, exchanged in trade_list:
        assert not used & {s, t}
        used.update((s, t))
        for j in range(4):
            a, c = m[4 + s, j], m[4 + t, j]
            for x in exchanged:
                a[x - 8], c[x - 8] = c[x - 8], a[x - 8]
    for i in range(4):
        for t in range(4, 57):
            m[i, t] = [8 + m[t, i].index(y) for y in G]
    return m


def compose(f, h):
    return tuple(f[z - 8] for z in h)


def test_chart(m):
    assert len(m) == 436
    for (i, j), perm in m.items():
        assert sorted(perm) == list(G)
        assert compose(perm, m[j, i]) == tuple(G)
    counts = Counter()
    for i, j in it.combinations(range(57), 2):
        paths = [m[i, j]] if (i, j) in m else []
        paths.extend(
            compose(m[h, j], m[i, h]) for h in range(57) if (i, h) in m and (h, j) in m
        )
        counts[len(paths)] += 1
        assert all(len(set(p)) == len(paths) for p in zip(*paths))
    assert counts == {4: 1590, 56: 6}
    return counts


def rank71(m):
    pivots = {}
    for t in range(4, 57):
        for k in range(56):
            a = {56 * i + m[t, i][k] - 8: 1 for i in range(4)}
            while a:
                j = min(a)
                if j not in pivots:
                    v = pow(a[j], -1, 71)
                    pivots[j] = {i: c * v % 71 for i, c in a.items()}
                    break
                v = a[j]
                for i, c in pivots[j].items():
                    a[i] = (a.get(i, 0) - v * c) % 71
                    if not a[i]:
                        del a[i]
            if len(pivots) == 221:  # 3 independent branch constants in the kernel
                return 221
    return len(pivots)


def example():
    return [(i, j, K) for i, j, k, K in b if (i, j) in banks[0]]


def tuples(m):
    return sorted(
        tuple(m[t, j][k] for j in range(4)) for t in range(4, 57) for k in range(56)
    )


if __name__ == "__main__":
    assert len(banks) == 8
    print(
        "Proper two-class switches by subgroup size:",
        sorted(Counter(k for i, j, k, K in b).items()),
    )
    print("Chosen class pairs:", banks[0])
    for name, m in [("original", chart()), ("switched", chart(example()))]:
        print(
            name, "available path counts by branch pair:", sorted(test_chart(m).items())
        )
        rank = rank71(m)
        print("common row rank mod 71", rank)
        assert rank == 221
    for i, j in E:
        nontranslations = 0
        for h in range(4, 57):
            route = compose(m[h, j], m[i, h])
            old = dif(rows[h - 4][i], rows[h - 4][j])
            changed = tuple(prod(y, rev(old)) for y in route)
            moved = [x for x in G if changed[x - 8] != x]
            if moved:
                assert len(moved) == 7
                x, cycle = moved[0], []
                while x not in cycle:
                    cycle.append(x)
                    x = changed[x - 8]
                assert set(cycle) == set(moved)
                nontranslations += 1
        assert nontranslations == 18
    print("All six boards have 38 untouched translations and 18 seven-cycle changes.")
    assert tuples(m) == tuples(chart()) and len(set(tuples(m))) == 2968
    print("The 2,968 quadruples are unchanged.")
