"""Exact checks for Rule 30 white gaps and center run bounds. NumPy and SciPy."""

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def check(ok):
    if not ok:
        raise ArithmeticError("failed certificate")


def scc(graph):
    return connected_components(graph, directed=True, connection="strong")[1]


def edge_table(gap):
    # A window is stored least-significant (earliest) bit first.
    # A nonzero edge value stores one plus the first post-white column.
    h = (gap-1)//2
    size = 2 << h
    out = np.empty(size, np.uint8)
    chunk = 1 << 18
    for i in range(0, size, chunk):
        b = np.arange(i, min(i+chunk, size), dtype=np.uint32)
        a = np.zeros_like(b)
        for _ in range(gap-1):
            a, b = b, (a >> 1) ^ (a | b)
        out[i:i+chunk] = ((b & 1) == 0)*(1+(a & 1))
    return out


def scalar(gap, q):
    # Separate unpacked recurrence on temporal sample lists.
    a = [0]*gap
    b = [(q >> i) & 1 for i in range(gap)]
    for i in range(gap-1):
        a, b = b, [a[j+1] ^ (a[j] | b[j]) for j in range(len(b)-1)]
    return 0 if b[0] else 1+a[0]


def cyclic_edges(gap):
    table = edge_table(gap)
    n = len(table)//2
    for q in (range(2*n) if gap <= 15 else
              [0, 1, n-1, n, n+1, 2*n-1, (0x325ef4a & (2*n-1))]):
        check(table[q] == scalar(gap, q))
    if gap % 2:
        check(np.all((table[:n] == 0) ^ (table[n:] == 0)))
    # Interleave the two edges from each vertex to build a CSR graph.
    deg = (table[:n] != 0).astype(np.uint8) + (table[n:] != 0)
    ptr = np.empty(n+1, np.int32)
    ptr[0] = 0
    np.cumsum(deg, dtype=np.int32, out=ptr[1:])
    del deg
    dest = np.empty(ptr[-1], np.int32)
    chunk = 1 << 17
    for i in range(0, n, chunk):
        end = min(n, i+chunk)
        r = np.arange(i, end, dtype=np.int32)
        for offset in (0, n):
            q = r + offset
            active = table[q] != 0
            p = ptr[r] if not offset else ptr[r+1]-1
            dest[p[active]] = q[active] >> 1
    comp = scc(csr_matrix((np.ones(len(dest), dtype=np.uint8), dest, ptr),
                          shape=(n,n)))
    del dest, ptr
    by_component = {}
    for i in range(0, len(table), chunk):
        q = np.arange(i, min(i+chunk, len(table)), dtype=np.int32)
        src = q & (n-1)
        dst = q >> 1
        good = (table[q] != 0) & (comp[src] == comp[dst])
        for j in q[good].tolist():
            u, v = j & (n-1), j >> 1
            by_component.setdefault(int(comp[u]), []).append((u,v,int(table[j])-1))
    return by_component


def opposite_cycle(edges):
    verts = sorted({u for u, v, label in edges})
    idx = {v:i for i,v in enumerate(verts)}
    n = len(verts)
    def pair(v,w):
        return n*idx[v] + idx[w]
    arcs = [(pair(u,p), pair(v,q), pair(p,u))
            for u,v,b in edges for p,q,d in edges if b != d]
    if not arcs:
        return False
    a,b,_ = zip(*arcs)
    c = scc(csr_matrix((np.ones(len(arcs), np.uint8),(a,b)), shape=(n*n,n*n)))
    return any(c[x] == c[y] == c[z] for x,y,z in arcs)


def gaps():
    hits = []
    for k in range(2,48):
        groups = cyclic_edges(k)
        for edges in groups.values():
            if opposite_cycle(edges):
                size = len({u for u,v,b in edges})
                hits.append((k,len(edges),size))
        print("gap",k,"cyclic edges",sum(map(len,groups.values())))
    print("component hits (gap, edges, vertices)", hits)
    check(sorted(hits) == [(5,2,2),(21,4,4),(23,10,10)])


def orbit():
    # Leftmost cell is bit zero. Verify orientation on signed physical sites.
    x = 1
    c = []
    rows = []
    sites = {0}
    for t in range(16500):
        c.append((x >> t) & 1)
        if t <= 3208:
            rows.append(x & ((1 << 400)-1))
        if t < 128:
            check(x == sum(1 << (j+t) for j in sites))
            sites = {j for j in range(-t-1,t+2)
                     if (j-1 in sites) != (j in sites or j+1 in sites)}
        x = (x << 2) ^ (x | (x << 1))
    check(rows[3200] == rows[3208] and rows[3200] != rows[3204])
    check(all((rows[t] >> 399) == 0 for t in range(3200,3208)))
    # Test each start against the maximal visible run and verify it ends.
    slack = [10**9]*2
    end = len(c)
    for a in reversed(range(512, len(c))):
        if a+1 < len(c) and c[a] != c[a+1]:
            end = a+1
        if a >= 16384:
            continue
        check(end < len(c))
        t, L = a.bit_length()-1, end-a
        s = 3*a-5*L-72*t-238 if c[a] else a-L-24*t-85
        slack[c[a]] = min(slack[c[a]], s)
    print("small-start slacks white, black",slack)
    check(min(slack) >= 0)


if __name__ == "__main__":
    orbit()
    gaps()
