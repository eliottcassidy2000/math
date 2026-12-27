"""Exact semilinear four-branch calculation. Run with Python >= 3.9 and assertions enabled."""
from math import comb, gcd
from itertools import product, permutations, combinations
from collections import Counter

def times(a, b):
    """Binary polynomial multiplication modulo t^3+t+1."""
    if not b:
        return 0
    return (a if b & 1 else 0) ^ times(a * 2 ^ (11 if a & 4 else 0), b // 2)
T = [[times(i, j) for j in range(8)] for i in range(8)]
G = [(a, b, c, d) for (a, b, c, d) in product(range(8), repeat=4) if T[a][d] ^ T[b][c] == 1]

def matmul(m, n):
    (a, b, c, d) = m
    (e, f, g, h) = n
    return (T[a][e] ^ T[b][g], T[a][f] ^ T[b][h], T[c][e] ^ T[d][g], T[c][f] ^ T[d][h])

# Lexicographic SL(2,8), then cosets T\G and the semilinear action.
index = {A: i for (i, A) in enumerate(G)}
Y = range(504)
M0 = [[index[matmul(m, n)] for n in G] for m in G]
I = index[1, 0, 0, 1]
J0 = [index[d, b, c, a] for (a, b, c, d) in G]
sq = [index[tuple((T[z][z] for z in m))] for m in G]
frob = [list(Y), sq, [sq[sq[y]] for y in Y]]
tor = [y for (y, (a, b, c, d)) in enumerate(G) if b == c and d == a ^ b]
assert len(tor) == 9 and all((frob[1][y] in tor for y in tor))
R = sorted({min((M0[t][g] for t in tor)) for g in Y})
ind = {M0[t][g]: i for (i, g) in enumerate(R) for t in tor}
action = [[ind[frob[-j][M0[r][g]]] for r in R] for j in range(3) for g in Y]
M = [[504 * ((i + j) % 3) + M0[x][frob[i][y]] for j in range(3) for y in Y] for i in range(3) for x in Y]
J = [504 * (-i % 3) + frob[-i][J0[x]] for i in range(3) for x in Y]
Y = range(1512)
assert len(R) == 56 and len(set(map(tuple, action))) == 1512
assert all(sorted(row) == list(range(56)) for row in action)

# A[i][x] is the conjugate of x by i.
A = [[M[M[J[i]][x]][i] for x in Y] for i in Y]

def order(x):
    i = 1
    t = x
    while t != I:
        t = M[t][x]
        i += 1
    return i
ordr = [order(x) for x in Y]
good = [all((j != v for (j, v) in enumerate(row))) for row in action]
D = [x for x in Y if good[x]]

def subgroup(X):
    S = {I}
    st = [I]
    while st:
        v = st.pop()
        for y in X:
            u = M[v][y]
            if u not in S:
                S.add(u)
                st.append(u)
    return S

def relabel(XYZ):
    """Read three closed triangle products from the new base vertex."""
    (x, y, z) = XYZ
    E = [[I] * 4, [I, I, x, y], [I, J[x], I, z], [I, J[y], J[z], I]]
    for (i, j, k, l) in permutations(range(4)):

        def tri(a, b):
            return M[M[E[i][a]][E[a][b]]][E[b][i]]
        yield (tri(j, k), tri(j, l), tri(k, l))

def orbit(G, S):
    used = set()
    for x in S:
        if x not in used:
            used.update((a[x] for a in G))
            yield (x, [a for a in G if a[x] == x])

def gen():
    """Stabilizer chains, followed by the 24 permutations of the base."""

    def canonical(v):
        (x, y, z) = v
        return min(((a[x], a[y], a[z]) for a in to[x]))
    st = Counter()
    reps = []
    to = {}
    for x in D:
        m = min((a[x] for a in A))
        to[x] = [a for a in A if a[x] == m]
    for (x, stab) in orbit(A, D):
        for (y, stab2) in orbit(stab, D):
            if not good[M[J[x]][y]]:
                continue
            for (z, stab3) in orbit(stab2, D):
                if not good[M[x][z]] or not good[M[y][J[z]]] or (not good[M[M[x][z]][J[y]]]):
                    continue
                st['admissible'] += len(A) // len(stab3)
                st['conj'] += 1
                q = (x, y, z)
                if any((canonical(w) < q for w in relabel(q))):
                    continue
                st[len(subgroup(q))] += 1
                reps.append(q)
    print('ordered, conjugacy, branch classes', st['admissible'], st['conj'], len(reps))
    assert (st['admissible'], st['conj'], len(reps)) == (25500312, 16898, 752)
    return reps

def adj(q, act=action):
    n = len(act[0])
    V = [[] for _ in range(n * 4)]
    for ((a, b), w) in zip(combinations(range(4), 2), [I, I, I, *q]):
        for (i, j) in enumerate(act[w]):
            V[a * n + i].append(b * n + j)
            V[b * n + j].append(a * n + i)
    return V

def basis(V, lam, p=71):
    """Sparse echelon reduction, with one solution per free variable."""
    n = len(V)
    pivots = {}
    for (i, row) in enumerate(V):
        r = {j: 1 for j in row}
        r[i] = -lam
        while r:
            i = min(r)
            if i not in pivots:
                sc = pow(r[i], -1, p)
                pivots[i] = {j: x * sc % p for (j, x) in r.items() if j != i}
                break
            sc = r.pop(i)
            for (j, d) in pivots[i].items():
                x = (r.get(j, 0) - sc * d) % p
                if not x:
                    r.pop(j, None)
                else:
                    r[j] = x
    for j in range(n):
        if j not in pivots:
            v = [0] * n
            v[j] = 1
            for i in sorted(pivots, reverse=True):
                v[i] = -sum((x * v[k] for (k, x) in pivots[i].items())) % p
            assert all(((sum((v[j] for j in r)) - lam * v[i]) % p == 0 for (i, r) in enumerate(V)))
            yield v

def ext(V):
    """Complementary pairs of exterior lists after deleting internal routes."""
    n = len(V) // 4
    out = {}
    for (a, b) in combinations(range(4), 2):
        L = []
        for i in range(a * n, (a + 1) * n):
            forbid = set(V[i])
            for k in V[i]:
                forbid.update(V[k])
            for j in range(b * n, (b + 1) * n):
                if j not in forbid:
                    L.append((i, j))
        assert len(L) == 2968
        out[a, b] = L
    return [(out[0, i], out[tuple((k for k in (1, 2, 3) if k != i))]) for i in (1, 2, 3)]

def histogram(z, ex):
    """Largest of the three lower bounds for the number of broken rows."""
    vals = []
    for (P, Q) in ex:
        W = [0] * 71
        for (i, j) in P:
            W[(z[i] + z[j]) % 71] += 1
        for (i, j) in Q:
            W[-(z[i] + z[j]) % 71] -= 1
        vals.append(sum(map(abs, W)) // 2)
    return max(vals)

def qproj(B, V, lam):
    """Projective singular points of the lifted form on the kernel."""
    n = len(B)
    Y = [[(sum((v[j] for j in adj)) - lam * v[i]) // 71 for (i, adj) in enumerate(V)] for v in B]
    Q = [[sum((x * y for (x, y) in zip(u, v))) % 71 for v in Y] for u in B]
    for k in range(n):
        for s in product(range(71), repeat=n - k - 1):
            z = (0,) * k + (1,) + s
            if sum((Q[i][j] * z[i] * z[j] for i in range(n) for j in range(n))) % 71 == 0:
                yield [sum((a * b for (a, b) in zip(z, v))) % 71 for v in zip(*B)]


def arithmetic():
    """The three CRT coordinates and the two Fibonacci actions."""
    assert gcd(3**7 - 2**7, 5 * 2**7 - 1) == 71
    assert 2**7 % 71 == 3**7 % 71 == pow(5, -1, 71) == 57
    assert 6**7 % 71 == 54 and 2**16 % 71 == 3
    assert sorted(i for i in range(71) if (i*i-i-1) % 71 == 0) == [9, 63]
    assert [next(i for i in range(1, 71) if pow(x, i, 71) == 1)
            for x in (2, 9, -8, 48)] == [35, 35, 70, 7]
    assert [(1+r+r**3) % 71 for r in (48, pow(48, -1, 71))] == [23, 68]
    assert (1 * 17 - 16**2) % 35 == 6
    a, b = 0, 1
    scalars = []
    for i in range(1, 81):
        a, b = b, (a+b) % 35
        if not a:
            scalars.append((i, b))
    assert scalars == [(40, 6), (80, 1)]
    assert len({(n % 7, n % 8, n % 9) for n in range(8, 512)}) == 504
    S = index[0, 1, 1, 0]
    assert all(A[S][t] == J[t] for t in tor)
    assert max(ordr[t] for t in tor) == 9
    B = [i for i, (_, _, c, _) in enumerate(G) if not c]
    assert len(B) == 56 and len({M[t][h] for t in tor for h in B}) == 504
    print('CRT and Fibonacci checks passed, scalar times', scalars)
    print('order, derangement, count', sorted(Counter(zip(ordr, good)).items()))


def split_multisets():
    """All completely split X^8 + aX + b. Treat repeated roots exactly."""
    split = []
    for a, b in product(range(71), repeat=2):
        if a == b == 0:
            continue
        roots = [x for x in range(71) if (x**8+a*x+b) % 71 == 0]
        # A repeated root is nonzero and the second derivative is 56 x^6.
        mult = sum(1 + int((8*x**7+a) % 71 == 0) for x in roots)
        if mult == 8:
            split.append((a, b))
    assert split == sorted({(-pow(t, 7, 71) % 71, 0) for t in range(1,71)})
    print('nonzero split cases (a,b)', split)


def waves(m, V, B):
    """Two-dimensional component kernels. Verify the required coefficients."""
    S = {0}
    todo = [0]
    while todo:
        for j in V[todo.pop()]:
            if j not in S:
                S.add(j)
                todo.append(j)
    assert len(S) == 4*m
    C = [v for v in B if any(v[j] for j in S)]
    assert len(C) == 2 and all(not x or i in S for v in C for i,x in enumerate(v))
    U, W = list(qproj(C, V, -8))
    z = [x+y for x,y in zip(U, W)]
    mixed = sum(z[i]*(8*z[i]+sum(z[j] for j in V[i])) for i in S)//71 % 71
    assert mixed

    # All six omitted pair lists inside the component.
    omit = {}
    for a, b in combinations(range(4), 2):
        omit[a,b] = []
        for i in S:
            if i//56 != a:
                continue
            forbidden = set(V[i])
            for k in V[i]:
                forbidden.update(V[k])
            omit[a,b].extend((i,k) for k in forbidden if k//56 == b)
        assert len(omit[a,b]) == 3*m

    def coefficient(d, j):
        """Coefficient of A^(d-j) B^j in the linear part of the three moments."""
        def term(x, y):
            return comb(d,j) * pow(x,d-j,71) * pow(y,j,71) % 71
        L = [sum(term(U[k], W[k]) for k in S if k//56 == i) % 71 for i in range(4)]
        R = {(a,b): sum(term(U[u]+U[v], W[u]+W[v]) for u,v in pairs) % 71
             for (a,b), pairs in omit.items()}
        if (d - 2*j) % 7:
            assert not any(L) and not any(R.values())
        for (a,b) in R:
            R[a,b] = (56*(L[a]+L[b]) - R[a,b]) % 71
        return tuple((R[0,i] - (-1)**d * R[tuple(k for k in (1,2,3) if k!=i)]) % 71
                     for i in (1,2,3))

    def det(d, j):
        x, y, _ = coefficient(d, j)
        u, v, _ = coefficient(d, d-j)
        return (x*v-y*u) % 71

    # Only the pure seventh powers can contribute after AB is forced to vanish.
    for d in range(1, 57):
        for j in range(d+1) if d <= 19 else [0, d]:
            coefficient(d, j)
    balanced = [coefficient(2*k,k)[0] for k in range(2, 5 if m == 14 else 7)]
    assert all(balanced)
    print('m, mixed form, balanced first entries', m, mixed, balanced)
    if m == 7:
        odd = [det(7+2*j, j) for j in range(7)]
        pure = [det(7*k, 0) for k in range(1,9)]
        assert all(odd) and all(pure)
        print('odd and pure determinants', odd, pure)
        split_multisets()
    else:
        # On this component the two pure waves are related by a scalar
        # times a branch-preserving permutation. Compare all coefficients
        # used, including branch sums needed for the cross terms.
        ratio = 46
        first = []
        for k in range(1, 5):
            d = 7*k
            x, y = coefficient(d, 0), coefficient(d, d)
            assert x[0] and all((b-ratio**k*a) % 71 == 0 for a,b in zip(x,y))
            first.append(x[0])
            for i in range(4):
                assert not sum(W[j]**d-ratio**k*U[j]**d for j in S if j//56 == i) % 71
        print('pure first entries, ratio', first, ratio)


def main():
    arithmetic()
    nullities = Counter()
    unresolved = []
    cases = gen()
    print('index, triangle triple, order, eigenvalue, nullity, isotropic lines, min mismatch')
    for i, q in enumerate(cases):
        m = len(subgroup(q))
        V = adj(q)
        for lam in (7, -8):
            B = list(basis(V, lam))
            nullities[m,lam,len(B)] += 1
            if len(B) <= 4:
                if not B:
                    continue
                ex = ext(V)
                dist = [histogram(z, ex) for z in qproj(B, V, lam)]
                if dist:
                    assert min(dist) > 0
                    print(i, q, m, lam, len(B), len(dist), min(dist))
            elif m in (7,14):
                assert lam == -8
                waves(m, V, B)
            else:
                unresolved.append((i,q,m,lam,len(B)))
    print('order, kernel eigenvalue, nullity, class count')
    for key in sorted(nullities):
        print(*key, nullities[key])
    print('unresolved', unresolved)
    assert unresolved == [(104, (0,15,51), 56, -8, 14)]


if __name__ == '__main__':
    main()
