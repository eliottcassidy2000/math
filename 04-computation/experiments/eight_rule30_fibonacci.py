"""Fibonacci time differences and Zeckendorf partitions of binary cuts."""
from fractions import Fraction as Fr
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import sys
import numpy as np


def check(test):
    if not test:
        raise ArithmeticError("failed exact check")


F = [0, 1]
while F[-1] < 10**7:
    F.append(F[-1] + F[-2])


def orbit(n):
    # Bit t+i is site i, with both physical boundaries retained.
    x, c, f = 1, [], []
    for t in range(n):
        y = (x << 2) ^ (x | (x << 1))
        c.append((x >> t) & 1)
        f.append(int(((x >> (t+1)) & 3) == 3) ^ int(((y >> (t+3)) & 3) == 3))
        x = y
    return c, f


def basis(rows):
    out = {}
    for row in rows:
        while row:
            p = row.bit_length()
            if p not in out:
                out[p] = row
                break
            row ^= out[p]
    for i in sorted(out):
        for j in out:
            if j > i and out[j] & (1 << (i-1)):
                out[j] ^= out[i]
    return sorted(out.values())


def words(u, d, L):
    w = sum(int(u[i]) << i for i in range(d))
    v = [w]
    for i in range(1, L):
        w = (w >> 1) | (int(u[i+d-1]) << (d-1))
        v.append(w)
    return v


def edges(w, a, b):
    return [x ^ y for h in (a, b) for x, y in zip(w, w[h:])]


def ranks(c, f, a, b, d):
    L = a+b-1
    x, y = words(c, d, L), words(f, d, L)
    C, G = (edges(z, a, b) for z in (x, y))
    both = [i | (j << d) for i, j in zip(C, G)]
    v = [i | (j << d) for i, j in zip(x, y)]
    check(basis(both) == basis([i ^ j for i, j in zip(v, v[1:])]))
    return tuple(len(basis(rows)) for rows in [C, G, C+G, both])


def lag_tests(c, f):
    for i in range(3, 24):
        a, b = F[i:i+2]
        L = a+b-1
        if i <= 12:
            w = [1 << j for j in range(L)]
            check(len(basis(edges(w, a, b))) == L-1)
            check(len(basis(edges(w[:-1], a, b))) == L-3)
        for d in range(1, 20):
            if L-d+1 <= 10 * (1 << (2*d-1)):
                break
            C, G, V, J = ranks(c, f, a, b, d)
            check(V == d and (C == d or (G == d and J == C+d)))
        if i in [8, 12, 16, 20, 23]:
            d = min(192, (L-1)//2)
            print("lags, width, ranks", a, b, d, ranks(c, f, a, b, d))
    a, b, d = 89, 144, 3
    check(ranks([0]*300, f, a, b, d) == (0, d, d, d))
    check(ranks(c, c, a, b, d) == (d, d, d, d))


def addresses(n):
    out = []
    def visit(j, x, path):
        if j >= n:
            out.append((x, path))
        else:
            visit(j+1, x, path+(0,))
            visit(j+2, x+F[j+2], path+(1,))
    visit(0, 0, ())
    check(sorted(x for x, z in out) == list(range(F[n+2])))
    for a in range(n//2+2):
        check(sum(sum(z) == a for x, z in out) == comb(n+1-a, a))
    return out


def children(addr, depth):
    groups = {}
    for x, path in addr:
        pair = groups.setdefault(path[:depth], [[], []])
        pair[path[depth]].append(x)
    check(len(groups) == 2**depth)
    return list(groups.values())


def grams(A):
    G = A @ A.T
    return int((G*G).sum())


def signed(A, r, s):
    a, b = r
    c, d = s
    U = A[np.ix_(a, c)] @ A[np.ix_(b, c)].T
    V = A[np.ix_(a, d)] @ A[np.ix_(b, d)].T
    return int((U*V).sum())


def local(A, r, s):
    def purity(u, v):
        return Fr(grams(A[np.ix_(u, v)]), (len(u)*len(v))**2)
    x, y = sum(r, []), sum(s, [])
    P = purity(x, y)
    D = sum(Fr(len(u)*len(v), len(x)*len(y))*purity(u, v) for u in r for v in s)
    K = Fr(signed(A, r, s), len(r[0])*len(r[1])*len(s[0])*len(s[1]))
    check(P <= D <= 9*P and 81*P <= 72*D+16*K and 4*abs(K) <= 9*D)


def controls():
    for bits in product([-1, 1], repeat=9):
        A = np.array(bits).reshape(3, 3)
        r, s = [[0, 2], [1]], [[1], [0, 2]]
        check(signed(A, r, s) == sum(A[i,k]*A[j,k]*A[i,l]*A[j,l]
                                     for i,j,k,l in product(*r,*s)))
        local(A, r, s)
    r = [[0], [1]]
    for bits in product([-1, 0, 1], repeat=4):
        local(np.array(bits).reshape(2, 2), r, r)
    A = np.ones((3, 3), dtype=int)
    A[2, 2] = -1
    check(Fr(grams(A), 81) == Fr(49, 81))


def decoded_cut(data):
    # Obtain an entire 32 by 32 matrix without reading its column anchors.
    from eight_rule30_flip import collision, MASK, decode
    x, obs = 1, []
    for t in range(2055):
        obs.append(collision(x >> (t+1)))
        x = (x << 2) ^ (x | (x << 1))
    B = np.ones((32, 32), dtype=np.int64)
    for y in range(32):
        for i in range(31):
            t = 1024+32*y+i
            v = tuple(o & m for o, m in zip(obs[t-1:t+8], MASK))
            B[i+1, y] = B[i, y]*(1-2*decode(v))
    A = (1-2*data[1024:2048].astype(np.int64)).reshape(32, 32).T
    check(np.array_equal(A @ A.T, B @ B.T))
    print("decoded 32-square Gram numerator", grams(B))


def shell(data, k):
    w = 1 << k
    n = next(i for i in range(1, 25, 2) if F[i+2] >= w)
    addr = addresses(n)
    size = len(addr)
    A = np.zeros((size, size), dtype=np.float64)
    A[:w, :w] = (1-2*data[w*w:2*w*w].astype(float)).reshape(w, w).T
    check(size**4 < 2**53)
    # Every dot, square, product and absolute sum is an integer of
    # size <= size**4. Cast back to integers before normalization.
    g = grams(A[:w, :w])
    print("cut", w, n, size, "gram", g, "D", float(Fr(w**4, g)))
    for depth in (0, 1, 2, 4, 8):
        if 2*depth+1 > n:
            continue
        pairs = children(addr, depth)
        check(all(3*min(map(len,p)) >= sum(map(len,p)) for p in pairs))
        K = Fr(0)
        for r, s in product(pairs, repeat=2):
            mass = len(r[0]+r[1])*len(s[0]+s[1])
            den = len(r[0])*len(r[1])*len(s[0])*len(s[1])
            K += Fr(mass*signed(A, r, s), size**2*den)
        print("  depth", depth, "K", K, float(K))


if __name__ == "__main__":
    raw = Path(sys.argv[1]).read_bytes()
    check(sha256(raw).hexdigest() == "7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435")
    bits = np.frombuffer(raw, dtype=np.uint8)
    c, f = orbit(76000)
    check(bytes(c) == raw[:len(c)])
    lag_tests(c, f)
    controls()
    decoded_cut(bits)
    for k in [8, 10, 11]:
        shell(bits, k)
