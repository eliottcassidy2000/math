"""An independent 4-star family using three one-column switches."""

from itertools import combinations, product
from check_six import (
    X,
    Y,
    E,
    G,
    g,
    prod,
    dif,
    phi,
    gen,
    rev,
    U,
    rank71,
    test_chart,
    compose,
)

p = [
    42,
    13,
    26,
    37,
    10,
    32,
    40,
    20,
    30,
    43,
    7,
    28,
    0,
    49,
    3,
    6,
    29,
    8,
    11,
    39,
    12,
    16,
    2,
    24,
    45,
    21,
    1,
    19,
    51,
    15,
    4,
    33,
    44,
    17,
    41,
    48,
    27,
    18,
    9,
    14,
    22,
    5,
    36,
    47,
    52,
    46,
    23,
    25,
    50,
    38,
    35,
    34,
    31,
]
assert sorted(p) == list(range(53))
P = {X[x]: X[p[k // 3 * 3 + (k + 1) % 3 if k < 51 else k]] for k, x in enumerate(p)}
R = [(8, x, phi(P[x]), phi(phi(P[P[x]]))) for x in X]
assert sorted(dif(x, phi(P[x])) for x in X) == Y
T = set(p[:12])
H = {}
for i, j in combinations(sorted(set(range(53)) - T), 2):
    K = gen([prod(x, rev(y)) for x, y in zip(R[i], R[j])])
    if len(K) == 7:
        H[i, j] = K
assert len(H) == 9
banks = []
for n in range(len(H) + 1):
    for pairs in combinations(H, n):
        I = set(sum(pairs, ()))
        if len(I) == 2 * n and all(I & set(pair) for pair in H):
            banks.append(pairs)


def build(swaps=banks[3]):
    m = {(i, j): [prod(x, a) for x in G] for (i, j), a in g.items()}
    for t, z in enumerate(R):
        for i, a in enumerate(z):
            m[t + 4, i] = [prod(x, a) for x in G]
    for s, (i, h) in enumerate([(1, 12), (3, 10), (2, 14)]):
        classes = p[s:12:3]
        involutions = set()
        for j in range(4):
            if i == j:
                continue
            D = [dif(R[t][i], R[t][j]) for t in classes]
            assert len(set(D)) == 4
            involutions.add(tuple(D.index(prod(h, x)) for x in D))
        assert len(involutions) == 3
        for t in classes:
            m[4 + t, i] = [h if a == 8 else 8 if a == h else a for a in m[4 + t, i]]
    for a, b in swaps:
        for i in range(4):
            f, z = m[a + 4, i], m[b + 4, i]
            for x in H[a, b]:
                f[x - 8], z[x - 8] = z[x - 8], f[x - 8]
    for t in range(4, 57):
        for i in range(4):
            m[i, t] = [8 + m[t, i].index(x) for x in G]
    return m


def check_words():
    Q = [U(a) for a in R]
    assert all(sum(c) % 7 == 0 for c in zip(*Q))
    assert len(banks) == 5
    for pairs in banks:
        I = set(sum(pairs, ()))
        V = [[(x - y) % 7 for x, y in zip(Q[i], Q[j])] for i, j in pairs]
        pool = {}
        for w in product((-1, 0, 1), repeat=len(pairs)):
            v = tuple(sum(x * y for x, y in zip(w, c)) % 7 for c in zip(*V))
            pool.setdefault(v, []).append(w)
        count, t = min((len(pool.get(q, [])), k) for k, q in enumerate(Q) if k not in I)
        words = pool.get(Q[t], [])
        assert not words or len(words) == 1 and any(words[0])
        print(pairs, "class", t, "target", Q[t], "words", words)


if __name__ == "__main__":
    initial = build(())
    crossing = 0
    for i, j in combinations(range(53), 2):
        if not {i, j} & T:
            continue
        crossing += 1
        steps = [compose(initial[k, j + 4], initial[i + 4, k]) for k in range(4)]
        orbit = {8}
        while True:
            new = orbit | {f[x - 8] for f in steps for x in orbit}
            if new == orbit:
                break
            orbit = new
        assert len(orbit) == 56
    print("Class pairs meeting the three four-class sets, all transitive", crossing)
    m = build()
    print("Paths", sorted(test_chart(m).items()))
    rank = rank71(m)
    print("rank mod 71", rank)
    assert rank == 221
    for i, j in E:
        changed_sizes = []
        for t, z in enumerate(R):
            original = dif(z[i], z[j])
            path = compose(m[4 + t, j], m[i, 4 + t])
            delta = tuple(prod(y, rev(original)) for y in path)
            moved = [x for x in G if delta[x - 8] != x]
            if not moved:
                continue
            x = moved[0]
            cycle = []
            while x not in cycle:
                cycle.append(x)
                x = delta[x - 8]
            assert set(cycle) == set(moved)
            changed_sizes.append(len(cycle))
        assert changed_sizes.count(7) == 12
        assert changed_sizes.count(2) == (4 if i == 0 else 8)
        assert set(changed_sizes) == {2, 7}
        # Union of translated transposition supports, closed under one 7-cycle.
        # The two support points differ by an element of order two.
        for t in T:
            z = R[t]
            orig = dif(z[i], z[j])
            path = compose(m[4 + t, j], m[i, 4 + t])
            moved = [x for x, y in zip(G, path) if prod(x, orig) != y]
            if moved:
                a, b = moved
                assert len(gen([prod(a, rev(b))])) == 2
    print("Six boards with transpositions, seven-cycles and more than 28 translations")
    check_words()
