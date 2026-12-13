# Shortest private prime relays: exact frozen-bank heights

Start from the [exit/return atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d1745f2f7a4965ee6da9c1ba3fa7d805d4380ab5/abstract-concepts/first-exit-first-return-shared-contact-register.md) and the [fixed-port prime relay](https://github.com/eliottcassidy2000/abstract-structures/commit/ea589ea711bdf7d7dd11eaf1bcec032922440e41). In the frozen bank of primes at most 97, first minimize the number of edges, then the maximum label along the path. An ordinary relay excludes other bank vertices; a private induced relay also excludes unintended edges among the path and bank vertices.

| Pair | Shortest length | Minimum height | Minimum private height | Private witness |
|---|---:|---:|---:|---|
| 37,43 | 3 | 1259 | 1259 | 37–1259–857–43 |
| 37,67 | 3 | 2879 | 2879 | 37–2879–257–67 |
| 43,67 | 4 | 857 | 7607 | 43–857–7607–1229–67 |

The last ordinary witness is 43–857–167–509–67, but 167 touches 2,29,89. This explains why the same number can be the useful middle relay and the obstacle to a private extension. Every displayed optimum is unique with the ordered endpoints held fixed.

Length lower bounds: the three marks are isolates in the bank and opposite mod-four residues are required for each edge between odd prime labels. For 43,67, the only equal-parity divisor pairs for the root difference equation (t−s)(t+s)=24 give common labels −42,−18; thus no two-edge path exists. The explicit witnesses attain the parity-limited lengths. For height optimality enumerate under the largest witness, 7607, using square roots to generate candidate neighbors. All minima above are among the shortest paths, not among unrestricted lengths; the latter ordinary heights are 383,419,419 by the [frozen bank computation](https://github.com/eliottcassidy2000/math/blob/aa308fafb05d1cbfef85f61948ed1a4f72a79a38/research/frozen-prime-square-sum-bank-exits-and-relays.md).

```python
from math import isqrt
H=7607
P={n for n in range(2,H+1) if all(n%d for d in range(2,isqrt(n)+1))}
B={p for p in P if p<=97}
def adj(x,y): return x!=y and isqrt(x+y)**2==x+y
def nbr(p):
    return [s*s-p for s in range(isqrt(p+97)+1,isqrt(p+H)+1)
            if s*s-p in P and s*s-p!=p]
def contacts(x): return {p for p in B if adj(p,x)}
for a,b,k,m0,m1 in [(37,43,3,1259,1259),(37,67,3,2879,2879),(43,67,4,857,7607)]:
    W=[]; I=[]
    for x in nbr(a):
        for y in nbr(b):
            if x==y: continue
            paths = [(a,x,y,b)] if k==3 and adj(x,y) else []
            if k==4: paths=[(a,x,z,y,b) for z in nbr(x) if adj(z,y)]
            for p in paths:
                W.append((max(p),p))
                if contacts(x)=={a} and contacts(y)=={b} and (k==3 or
                        not contacts(p[2]) and not adj(x,y)): I.append(W[-1])
    for rows,m in [(W,m0),(I,m1)]:
        assert min(rows)[0]==m and sum(h==m for h,_ in rows)==1
        print(min(rows))
```

This gives exact finite minimum heights for three fixed pairs. It does not settle arbitrary prime-labeled returns or the conjectural production of infinitely many private relays.

## Full private height–length frontier

Filter the outside prime graph by rejecting any vertex with a contact in B apart from the two endpoints. A shortest path in the remaining graph has no chord, including a chord to either endpoint, since a chord would shorten it. Conversely every private induced path survives the filter. Therefore ordinary BFS in this filtered graph computes the optimal private length at every height.

| Pair | Undominated (height, length) |
|---|---|
| 37,43 | (1259,3) |
| 37,67 | (2543,7), (2879,3) |
| 43,67 | (1319,6), (7607,4) |

New low-height witnesses are 37–2267–2357–2543–2081–419–257–67 and 43–281–1319–1181–419–257–67. Longer rails save little height for 37,67 but more than a factor of five for 43,67. Once a path attains the parity-limited minimum length, larger heights can introduce no new undominated points.

```python
from collections import deque
for a,b,wanted in [(37,43,[(1259,3)]),(37,67,[(2543,7),(2879,3)]),
                   (43,67,[(1319,6),(7607,4)])]:
    L={q for q in P-B if not (contacts(q)-{a,b})} | {a,b}
    A={q:[r for r in L if adj(q,r)] for q in L}
    front=[]; best=H
    for h in sorted(P-B):
        D={a:0}; Q=deque([a])
        while Q and b not in D:
            u=Q.popleft()
            for v in A[u]:
                if v<=h and v not in D:
                    D[v]=D[u]+1; Q.append(v)
        if b in D and D[b]<best:
            best=D[b];front.append((h,best))
    assert front==wanted
```
