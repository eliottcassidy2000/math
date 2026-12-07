from itertools import combinations, permutations
from math import factorial

def verify(n):
    E = list(combinations(range(n), 2))
    I = {e: i for i, e in enumerate(E)}
    m = len(E)
    lim = 1 << m
    H = [0] * lim
    for p in permutations(range(n)):
        used = backward = 0
        for a, b in zip(p, p[1:]):
            bit = 1 << I[min(a, b), max(a, b)]
            used |= bit
            if a > b:
                backward |= bit
        free = (lim - 1) ^ used
        s = free
        while True:
            H[s | backward] += 1
            if not s:
                break
            s = (s - 1) & free
    for j in range(m):
        b = 1 << j
        for i in range(0, lim, 2*b):
            for q in range(i, i+b):
                x, y = H[q], H[q+b]
                H[q], H[q+b] = x+y, x-y
    support = top = 0
    basis = {}
    for S, observed in enumerate(H):
        g = [[] for _ in range(n)]
        l = S.bit_count()
        for j, (a,b) in enumerate(E):
            if S >> j & 1:
                g[a].append(b)
                g[b].append(a)
        seen = set()
        c, sign = 0, 1
        ok = all(len(neighbors) <= 2 for neighbors in g)
        for v in range(n):
            if not ok:
                break
            if len(g[v]) != 1 or v in seen:
                continue
            u, prev, length = v, -1, 0
            c += 1
            while True:
                seen.add(u)
                nxt = next((t for t in g[u] if t != prev), None)
                if nxt is None:
                    break
                if u > nxt:
                    sign *= -1
                prev, u = u, nxt
                length += 1
            ok = length % 2 == 0
        ok = ok and all(not g[v] or v in seen for v in range(n))
        expected = sign*factorial(n-l)*(1 << (m-n+1+c)) if ok else 0
        if observed != expected:
            raise ValueError((n, S, expected, observed))
        support += bool(observed)
        if observed and l == 2*((n-1)//2):
            top += 1
            z = S
            while z:
                k = z.bit_length()-1
                if k not in basis:
                    basis[k] = z
                    break
                z ^= basis[k]
    return support, top, len(basis)

for n, expected in enumerate([(4,3,2),(13,12,5),(91,60,9),(511,450,14)], 3):
    got = verify(n)
    if got != expected:
        raise ValueError((n, expected, got))
    print(n, *got)
