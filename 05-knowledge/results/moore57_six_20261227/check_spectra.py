from itertools import permutations, product
from collections import Counter


def rank(mat):
    n = len(mat)
    for i in range(n):
        j = next((j for j in range(i, n) if mat[j][i]), None)
        if j is None:
            return False
        mat[i], mat[j] = mat[j], mat[i]
        v = mat[i]
        scale = pow(v[i], -1, 71)
        for k in range(i + 1, n):
            if a := mat[k][i]:
                mat[k] = [(x - a * scale * y) % 71 for x, y in zip(mat[k], v)]
    return True


for n in range(1, 6):
    P = list(permutations(range(n)))
    I = P[0]
    ans = Counter()
    witness = {}

    def compose(x, y):
        return tuple(x[i] for i in y)

    tables = [[P.index(compose(x, y)) for y in P] for x in P]
    inv = [r.index(0) for r in tables]
    g = range(len(P))
    C = [[tables[tables[s][x]][inv[s]] for x in g] for s in g]

    def auth(S, i):
        return [j for j in S if C[j][i] == i]

    def reps(S):
        return [i for i in g if min(C[j][i] for j in S) == i]

    for x in reps(g):
        T = auth(g, x)
        for y in reps(T):
            for z in reps(auth(T, y)):
                p = [I, I, I, P[x], P[y], P[z]]
                seen = {0}
                for i in range(n):
                    seen |= {d[j] for j in seen for d in p}
                if len(seen) < n:
                    continue
                ans["count"] += 1
                for val in [39, -2, 18]:
                    mat = [
                        [(-val) % 71 * int(i == j) for i in range(4 * n)]
                        for j in range(4 * n)
                    ]
                    for (a, b), u in zip(
                        [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], p
                    ):
                        for i, j in enumerate(u):
                            mat[a * n + i][b * n + j] = mat[b * n + j][a * n + i] = 1
                    if not rank(mat):
                        ans[val] += 1
                        witness.setdefault(val, (x, y, z))
    print(n, ans, witness, flush=True)
