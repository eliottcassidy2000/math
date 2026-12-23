# Petersen Moore-equality norm blocks exist: exact finite census

Ordered session 089. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000089-unconditional-pke-constant-depth/README.md). Pure graph/matrix investigation.

Following session 088, the first surviving degree is 3, r=10, k=16, n=65. We now close the **integer norm block** existence problem positively. This does NOT yet extend that block to a conference matrix of order 65.

Use vertices the 2-subsets of {0,1,2,3,4} in lexicographic order, Petersen R has edges between disjoint sets. Q_ii=1, Q_ij=−Q_ji=±2 on R edges. On each complement pair exactly one directed entry is ±4 and the other zero. Then QQᵀ=61I is attainable.

One explicit matrix (row/column indices 0..9):

```
1 -4 4 -4 0 0 0 2 2 2
0 1 -4 -4 4 2 -2 0 0 2
0 0 1 4 2 4 -2 4 2 0
0 0 0 1 -2 -2 -4 2 -4 4
4 0 -2 2 1 -4 0 0 4 2
-4 -2 0 2 0 1 0 -4 2 4
-4 2 2 0 4 -4 1 2 0 0
-2 4 0 -2 -4 0 -2 1 4 0
-2 -4 -2 0 0 -2 -4 0 1 -4
-2 -2 -4 0 -2 0 4 4 0 1
```

Direct row dot products: all diagonal 61, all 45 off-diagonal zero.

## Exhaustive count and reduction

Each row/column has three magnitude-four entries by the norm, so their positions give a balanced orientation O of the 6-regular complement. Enumerate orientations under the three-outgoing condition at each vertex. Discard those with odd mixed intersection count at any Petersen edge, as required by the previous mod-16 proof.

For each remaining orientation and each assignment of signs on the 15 Petersen edges, the signs of every magnitude-four entry are uniquely forced modulo 16. For a nonedge ij, let z be its unique common neighbor in R, a=Q_iz Q_jz/4, and let M be the number of mixed 2/4 intersections in rows i,j. The off-diagonal dot product modulo 16 gives sign c of the one magnitude-four entry from c+a+2M≡0 mod4, so c=−a when M even and c=a when M odd.

Diagonal sign conjugation preserves Q_ii=1, orientation, and the norm. Fix signs +2 in ascending direction on a spanning tree; the remaining six signs range over 64 cases. Every labeling has exactly 2^9 sign conjugates, since the Petersen graph is connected.

Exact census (fixed labels, mod diagonal conjugation):

* balanced orientations: 47504
* satisfying the mod-16 edge parity: 2776
* candidate matrices after sign gauge and forced complement signs: 177664
* matrices satisfying the full norm: **264**
* before sign gauge: **135168** labeled norm matrices

The first failing off-diagonal dot-product histogram for the other candidates: {"16":73880,"32":34607,"48":653,"-32":10885,"-16":57375}.

## Reproducible exhaustive algorithm

```python
from itertools import combinations, product
V=list(combinations(range(5),2))
R=[[int(not set(a)&set(b)) for b in V] for a in V]
E=[(i,j) for i,j in combinations(range(10),2) if R[i][j]]
C=[(i,j) for i,j in combinations(range(10),2) if not R[i][j]]
tree={(0,7),(0,8),(0,9),(1,9),(2,8),(3,7),(4,9),(5,8),(6,7)}
rest=[e for e in E if e not in tree]
O=[[0]*10 for _ in V]; out=[0]*10; rem=[6]*10
counts=[0,0,0,0]
def mixed(i,j):
    return sum(R[i][z]*O[j][z]+R[j][z]*O[i][z] for z in range(10))
def check():
    counts[0]+=1
    if any(mixed(i,j)%2 for i,j in E): return
    counts[1]+=1
    meta=[(i,j,next(z for z in range(10) if R[i][z] and R[j][z]),mixed(i,j)%2) for i,j in C]
    for bits in product([1,-1],repeat=6):
        signs=dict(zip(rest,bits))
        Q=[[int(i==j) for j in range(10)] for i in range(10)]
        for i,j in E:
            Q[i][j]=2*signs.get((i,j),1); Q[j][i]=-Q[i][j]
        for i,j,z,b in meta:
            c=Q[i][z]*Q[j][z]//4*(1 if b else -1)
            if O[i][j]: Q[i][j]=4*c
            else: Q[j][i]=4*c
        counts[2]+=1
        if all(sum(Q[i][z]*Q[j][z] for z in range(10))==0 for i,j in combinations(range(10),2)):
            counts[3]+=1
def search(p=0):
    if p==len(C): check(); return
    i,j=C[p]; rem[i]-=1; rem[j]-=1
    for a,b in [(i,j),(j,i)]:
        out[a]+=1
        if all(out[x]<=3<=out[x]+rem[x] for x in (a,b)):
            O[a][b]=1; search(p+1); O[a][b]=0
        out[a]-=1
    rem[i]+=1; rem[j]+=1
search()
assert counts == [47504,2776,177664,264]
```

The independently executed enumeration used the same recursion in JavaScript. This recipe gives an independent-language replay.

## What remains

The block is precisely the signed Moore half that survived the pentagon veto: degree 3 succeeds while degree 2 fails. The next problem is the actual conference extension: reconstruct the 20×20 contrast block and simultaneously solve the complementary pair-sum and outside-vertex data of order 65. A local norm is not a global gluing, analogous to our absolute-shtuka Frobenius local versus global split. Other archive connections: four-vertex tournament signed matching, Petersen's ternary branching and the 1440 matching census. Peer inspiration: Neményi's support inequality and Hardy's distance cuts.
