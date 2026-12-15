"""Rule 30 eastern channels. CPython with NumPy. All certificate tests use integers."""
from collections import Counter
import numpy as np


def check(ok):
    if not ok:
        raise ArithmeticError("invalid certificate")


def graph(h):
    n = 1 << h
    def step(z, c, t):
        return (((z << 1) | c) ^ (z | (z >> 1) | (t << (h-1)))) & (n-1)
    table = [[(1 << step(z, c, 0)) | (1 << step(z, c, 1)) for z in range(n)]
             for c in range(2)]
    sets = [(1 << n)-1]
    index = {sets[0]: 0, 0: -1}
    edges = []
    for s in sets:
        out = [0, 0, 0]
        while s:
            z = (s & -s).bit_length()-1
            s &= s-1
            out[z & 1] |= table[0][z]
            out[2] |= table[1][z]
        for successor in out:
            if successor not in index:
                index[successor] = len(sets)
                sets.append(successor)
        edges.append(tuple(index[u] for u in out))
    return edges


def certify(g, q, length, numer, denom, tilt_n=1, tilt_d=1):
    # Floating point only proposes an integer test vector. q=0 stands for infinity.
    a, b, c = np.array(g).T
    x = np.ones(len(g)+1)
    x[-1] = 0
    for _ in range(148 if length == 1 else 38):
        y = np.zeros_like(x)
        def search(z, h, tilt):
            if h:
                u = np.empty_like(x)
                u[-1] = 0
                u[:-1] = z[a]+z[b]
                search(u, h-1, tilt)
                u[:-1] = z[c]
                search(u, h-1, tilt*tilt_n/tilt_d)
            elif q:
                y[:] += tilt * z**q
            else:
                np.maximum(y, z, out=y)
        search(x, length, 1.)
        if q > 1:
            y = y**(1/q)
        x = y/y[0]
    v = [int(round(t * 10**12)) for t in x]
    check(min(v[:-1]) > 0 and v[-1] == 0)

    # Verify all center blocks by integer transfer on the same graph.
    z = [0]*len(g)
    def visit(u, h, weight):
        if h:
            visit([u[i]+u[j] for i, j, _ in g]+[0], h-1, weight*tilt_d)
            visit([u[k] for _, _, k in g]+[0], h-1, weight*tilt_n)
        else:
            for t in range(len(g)):
                z[t] = z[t]+weight*u[t]**q if q else max(z[t], u[t])
    visit(v, length, 1)
    check(all(denom * z[i] <= numer * tilt_d**length * v[i]**max(1,q)
              for i in range(len(g))))
    print("q, block, tilt, bound", q or "inf", length, (tilt_n,tilt_d), (numer,denom))


def controls():
    # Actual Rule 30 seed, exact integers. Also compute center from launched rows.
    n, k = 65536, 16
    w, c, z = [], [], 1
    for t in range(n+k):
        c.append((z >> t) & 1)
        if t<n:
            w.append((z >> (t+1)) & ((1 << k)-1))
        z = z ^ ((z<<1) | (z<<2))
    for length in [8, 12, 16]:
        mask = (1 << length)-1
        left = Counter(x & mask for x in w)
        trace = Counter(sum(c[t+j] << j for j in range(length)) for t in range(n))
        check((len(left), len(trace)) ==
              ((41546, 41133) if length == 16 else (1 << length, 1 << length)))
        print("length, left, center", length, len(left), len(trace))
    # Independent signed-cell implementation.
    row = {0}
    for t in range(512):
        check((0 in row) == c[t] and
              w[t] == sum((i in row) << (-i-1) for i in range(-k,0)))
        row = {j for j in range(-t-1,t+2) if
               (j-1 in row) != (j in row or j+1 in row)}
    check(sum(c[:n]) == 32877)
    print("seed black count", sum(c[:n]))


if __name__ == "__main__":
    graph7 = graph(7)
    check(len(graph7) == 65798)
    certify(graph7, 1, 1, 282, 125)
    certify(graph7, 1, 1, 1453, 1000, 3, 10)
    certify(graph7, 1, 1, 4601, 1000, 13, 4)
    certify(graph7, 2, 1, 322, 125)
    certify(graph7, 5, 6, 4096, 1)
    certify(graph7, 0, 6, 167, 50)
    controls()
