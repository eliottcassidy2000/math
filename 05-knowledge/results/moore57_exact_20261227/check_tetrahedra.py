"""Finite controls for TETRAHEDRA.md. Python 3.9 or later. No packages."""
from collections import Counter
from math import comb


def models(m):
    # Relations aX=0 and bX+cY=0 on the two generators.
    for a in range(2, m + 1):
        if m % a:
            continue
        c = m // a
        for b in range(a):

            def order(i, j):
                return next((t for t in range(1, m + 1) if t * j % c == 0 and (t * i - t * j // c * b) % a == 0))
            o = tuple(sorted((order(i, j) for (i, j) in ((1, 0), (0, 1), (1, -1)))))
            if 1 in o:
                continue
            yield ((a, b, c), o)


def adjacency(L):
    (a, b, c) = L
    m = a * c

    def idx(i, x, y, s):
        return (2 * i + s) * m + y % c * a + (x - b * (y // c)) % a
    M = {}
    for i in range(4):
        for x in range(a):
            for y in range(c):
                for s in range(2):
                    u = idx(i, x, y, s)
                    M[u] = []
                    for j in range(4):
                        if j == i:
                            continue
                        t = 1 - 2 * s
                        (e, f) = sorted((i, j))
                        M[u].append(idx(j, x + t * ((e, f) == (1, 3)), y + t * ((e, f) == (2, 3)), s ^ (e != 0)))
    return [M[i] for i in range(8 * m)]


def ker(A, l):
    n = len(A)
    M = [[0] * n for i in A]
    for (i, r) in enumerate(A):
        for j in r:
            M[i][j] = 1
        M[i][i] = -l
    T = []
    N = []
    a = 0
    for j in range(n):
        b = next((i for i in range(a, n) if M[i][j]), None)
        if b is None:
            N.append(j)
            continue
        (M[a], M[b]) = (M[b], M[a])
        u = pow(M[a][j], 69, 71)
        M[a] = [u * x % 71 for x in M[a]]
        for i in range(n):
            if i != a and M[i][j]:
                u = M[i][j]
                M[i] = [(x - u * y) % 71 for (x, y) in zip(M[i], M[a])]
        T.append(j)
        a += 1
    for j in N:
        f = [0] * n
        f[j] = 1
        for (i, t) in enumerate(T):
            f[t] = -M[i][j] % 71
        yield f


def null(M):
    t = 0
    n = len(M)
    for j in range(n):
        b = next((i for i in range(t, n) if M[i][j] % 71), None)
        if b is None:
            continue
        (M[t], M[b]) = (M[b], M[t])
        for i in range(t + 1, n):
            a = M[i][j] * pow(M[t][j], 69, 71)
            M[i] = [(x - a * y) % 71 for (x, y) in zip(M[i], M[t])]
        t += 1
    return n - t


def kernel_sizes(g):
    A = adjacency(g)
    assert all((i in A[j] for (i, row) in enumerate(A) for j in row))
    assert all((len({i, *r, *(k for j in r for k in A[j])}) == 10 for (i, r) in enumerate(A)))
    ans = []
    for l in (7, -8):
        B = list(ker(A, l))
        ans.append(len(B))
        R = [[sum((f[j] for j in r)) - l * f[i] for (i, r) in enumerate(A)] for f in B]
        assert all((v % 71 == 0 for row in R for v in row))
        Q = [[sum((x * (y // 71) for (x, y) in zip(f, r))) % 71 for f in B] for r in R]
        assert Q == [list(row) for row in zip(*Q)]
        assert not null(Q)
    return tuple(ans)


def support_check():
    for u in range(119, 126):
        best = -10 ** 8
        for a in range(u // 4 + 1):

            # 12 times the surplus. Bound cross pairs by Cauchy on the three other branches.
            cross12 = 6 * (u * u - a * a) - 2 * (u - a) ** 2
            low = max(1, 2 * (107 - u + a))
            high = u - 83
            if low > high:
                continue
            for k in range(4, u // low + 1):
                if k * high < u:
                    continue
                r = u - k * low
                opposite = 0
                for _ in range(k):
                    t = min(r, high - low)
                    opposite += (low + t) ** 2 // 4
                    r -= t
                assert r == 0
                best = max(best, 12 * opposite + cross12 - 3 * 223 * u)
        print('support', u, 'max surplus times 12', best)
        assert (best < 0) == (u <= 124)


def coverage_check():
    for o in (0, 2, 4):
        for e in range(5 - o):
            assert 8 * bool(o + e) <= 4 * o + 8 * e - 4 * comb(e, 2) - 3 * o * e
    tight = []
    for a in range(56):
        for b in range(56 - a):
            lhs = 7 * (72 * a + 144 * b - 4 * comb(b, 2) - 3 * a * b)
            rhs = 118 * (4 * a + 6 * b) + 1760
            assert lhs <= rhs
            if lhs == rhs:
                tight.append((a, b))
    print('coverage equality pairs', tight)
    Q = comb(57, 4)
    bound = 2 * ((28 * Q - 880 * comb(57, 2) + 353) // 354)
    gap = 3250 * bound // 20
    print('no flat set. defect per root, gap, Petersen cap', bound, gap, 266266000 - gap)


def partitions(types, n=28, j=0):
    if not n:
        yield ()
    for i in range(j, len(types)):
        t = types[i]
        if t[0] > n:
            break
        for rest in partitions(types, n - t[0], i):
            yield ((t,) + rest)


def dim_bound(P, i):
    # Skip up to 15 in half-size. Project onto the remaining components.
    dp = [0] * 16
    size = 0
    for t in P:
        (m, d) = (t[0], t[i])
        size += d
        for r in range(15, m - 1, -1):
            dp[r] = max(dp[r], dp[r - m] + d)
    return min(size // 2, size - dp[-1])


def run():
    support_check()
    coverage_check()
    types = []
    for m in range(3, 29):
        L = list(models(m))
        dims = Counter((kernel_sizes(g) for (g, o) in L))
        print('half-size', m, 'models', len(L), 'nullities', dict(sorted(dims.items())), flush=True)
        types.extend(((m,) + d for d in sorted(dims)))
        if m == 28:
            print('connected orders', dict(sorted(Counter((o for (g, o) in L)).items())))
    counts = Counter(((dim_bound(P, 1), dim_bound(P, 2)) for P in partitions(types)))
    print('dimension bounds and profile counts', dict(sorted(counts.items())))
    assert max((sum(t) for t in counts)) == 8
    assert max((max(t) for t in counts)) == 4
if __name__ == '__main__':
    run()
