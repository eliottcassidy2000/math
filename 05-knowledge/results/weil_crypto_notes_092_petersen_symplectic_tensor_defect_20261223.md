# Petersen frame defects form two orthogonal binary symplectic spaces

Ordered session 092. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000092-alekhnovich-kem-size-lower-bound/README.md). Independent finite geometry.

This strengthens session 091: **at least five of ANY thirteen paired rows must be exceptional** in a global Petersen frame. For most signed Petersen shore choices, the lower bound is seven, eight or nine.

## Binary Gram exactly recovers normalized signed triangles

For one shore write columns w_0,…,w_9∈{±1}^26. Write w_i·w_j=2g_ij for i≠j, g_ij∈{±1}. Let x_i=(w_i−w_0)/2 mod2 for i=1,…,9. Over F₂ the dot product for distinct i,j is

x_i·x_j = (26−2g_i0−2g_j0+2g_ij)/4 mod2
         = 1[g_i0 g_j0 g_ij=−1].

For i=j, the norm of the integral difference before reduction is 13−g_i0, an even integer, so the binary Gram has diagonal zero. Thus the 9×9 alternating matrix of signs of rooted triangles has rank ρ, the rank of the binary form on the span of the x_i. This rank is invariant under switching and root choice (changing the root is a linear change of difference basis).

On each good paired row as in session 091, every difference vector has equal binary entries in the two rows, whether the sign repeats or negates. Good pairs contribute zero to any of these dot products, including cross-shore dot products.

Let b be the number of exceptional pairs, restrict all difference vectors to their 2b rows, and denote the two spans U,V. They lie in the even-weight hyperplane E⊂F₂^{2b}; the dot product there is alternating with radical the all-ones line. Moreover U and V are mutually orthogonal: integral difference vectors from opposite shores have dot product zero since the original shore columns are orthogonal; reduction and removal of good pairs preserves it.

The quotient E/<1> is nondegenerate symplectic of dimension 2b−2. Each image of U,V contains a nondegenerate subspace of dimension its form rank ρ+,ρ−, respectively (choose symplectic pairs until only the radical remains). These two subspaces are orthogonal and disjoint. Hence

**ρ+ + ρ− ≤ 2b−2.**

This argument includes arbitrary row pairings and arbitrary signed shores.

## Signed Petersen rank census (64 classes)

Label vertices by lexicographic 2-subsets of five names, edges disjoint. Gauge edge signs by fixing a spanning tree positive. Each remaining sign assignment determines the half-Gram signs g along the edges and g_ij=−g_iz g_zj for a nonedge with unique common neighbor z. Minus shore gives the same census by negating all underlying edge signs.

The 64 assignments give rooted-triangle form ranks:
* rank 4: 3;
* rank 6: 45;
* rank 8: 16.

Thus b≥1+(ρ++ρ−)/2, yielding five through nine required exceptional pairs. Among 64² ordered shore choices, the lower bound distribution is b≥5:9, b≥6:270, b≥7:2121, b≥8:1440, b≥9:256 (sum4096). This is a bound, not an attainment census.

Reproducible exact rank code (Python):
```python
from itertools import combinations,product
V=list(map(set,combinations(range(5),2)))
E=[(i,j) for i,j in combinations(range(10),2) if not V[i]&V[j]]
C=[(i,j) for i,j in combinations(range(10),2) if V[i]&V[j]]
T={(0,7),(0,8),(0,9),(1,9),(2,8),(3,7),(4,9),(5,8),(6,7)}
F=[e for e in E if e not in T]
def rank(A):
    A=A[:]; r=0
    for j in range(9):
        p=next((i for i in range(r,len(A)) if A[i]>>j&1),None)
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        for i in range(r+1,len(A)):
            if A[i]>>j&1: A[i]^=A[r]
        r+=1
    return r
counts={}
for bits in product([1,-1],repeat=6):
    signs=dict(zip(F,bits))
    g=[[0]*10 for _ in V]
    for i,j in E: g[i][j]=g[j][i]=signs.get((i,j),1)
    for i,j in C:
        z=next(z for z in range(10) if not V[z]&V[i] and not V[z]&V[j])
        g[i][j]=g[j][i]=-g[i][z]*g[z][j]
    a=[sum(1<<j for j in range(9) if i!=j and g[0][i+1]*g[i+1][j+1]*g[0][j+1]<0) for i in range(9)]
    r=rank(a); counts[r]=counts.get(r,0)+1
assert counts=={4:3,6:45,8:16}
```

The same exhaustive Gaussian elimination was executed in JavaScript. Rank-four masks (little-endian signs, negative=1) are 0,25,38.

## Connections

The binary symplectic quotient is the same structural operation as the past eight-phase gluing register: remove the even-sum radical, retain named pair contrasts. The rooted triangle normal form is the tournament metagraph triangle-coboundary dictionary, and the two-shore capacity is a finite analogue of the information-budget version of arithmetic tensor geometry. It extends Neményi's conference support and the prior local/global Petersen reduction. No global order-65 solution yet.
