# The 12-word five-bit checksum obstruction is inclusion-minimal

**Finite exact.** For one wrong report and one announced erasure across the combined six phase coordinates and checksum bits, a trusted label calculation must give combined distance at least four. The six-bit optimality obstruction on words 0,1,4,8,32,33,34,35,36,38,40,42 cannot fit into five checksum bits. Deleting **any one** of these twelve words makes that small instance feasible with five bits. This is inclusion-minimality of the reported obstruction, not a proof that every 11-word subset of the whole 128-word model is feasible.

The instance is the [same six-coordinate phase witness](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md). Store the exact minimum phase distance between distinct labels by looking at all their successful phase vectors. Checksum labels require Hamming distance at least 4 minus that distance, or zero if negative.

In ascending word order W=0,1,4,8,32,33,34,35,36,38,40,42, the exact required-distance matrix off the diagonal is:
```
0 3 3 3 3 2 3 2 2 2 2 2
3 0 2 2 2 3 2 3 1 1 1 1
3 2 0 2 2 1 2 1 3 3 1 1
3 2 2 0 2 1 2 1 1 1 3 3
3 2 2 2 0 3 3 2 3 2 3 2
2 3 1 1 3 0 2 3 2 1 2 1
3 2 2 2 3 2 0 3 2 3 2 3
2 3 1 1 2 3 3 0 1 2 1 2
2 1 3 1 3 2 2 1 0 3 2 1
2 1 3 1 2 1 3 2 3 0 1 2
2 1 1 3 3 2 2 1 2 1 0 3
2 1 1 3 2 1 3 2 1 2 3 0
```

The explicit feasible five-bit labels, as decimals 0 through 31 in ascending order of the remaining eleven words, are:

| Deleted | Checksum labels |
|---:|---|
| 0 | 0, 18, 24, 10, 7, 20, 25, 1, 15, 13, 3 |
| 1 | 0, 7, 11, 13, 20, 30, 3, 10, 25, 6, 21 |
| 4 | 0, 7, 11, 13, 10, 30, 25, 20, 3, 6, 21 |
| 8 | 0, 7, 11, 13, 10, 30, 25, 6, 21, 20, 3 |
| 32 | 0, 7, 11, 13, 18, 14, 9, 24, 5, 3, 20 |
| 33 | 0, 7, 11, 13, 25, 14, 18, 22, 5, 3, 20 |
| 34 | 0, 7, 11, 13, 14, 9, 18, 5, 24, 20, 3 |
| 35 | 0, 7, 11, 13, 14, 18, 25, 5, 22, 20, 3 |
| 36 | 0, 7, 11, 13, 21, 26, 14, 9, 18, 3, 24 |
| 38 | 0, 7, 11, 13, 14, 9, 21, 26, 18, 24, 3 |
| 40 | 0, 7, 11, 13, 19, 28, 14, 9, 5, 24, 20 |
| 42 | 0, 7, 11, 13, 14, 9, 19, 28, 24, 5, 20 |

For nonfeasibility of all twelve, one may use any distance-three required edge. Translate all checksum labels by the first label to make that one zero, and permute the five bits so the second has its ones first. Its only possible labels are then 7,15,31. Recursively intersect the remaining domains with each selected word's Hamming-distance constraint and branch on the smallest surviving domain. All branches exhaust, without fixing any unnecessary word or using linearity. A direct implementation that only forwards domains (no singleton preprocessing) visits 11,856 nonempty search nodes.

```python
from itertools import combinations
W = [0,1,4,8,32,33,34,35,36,38,40,42]
R = [[0,3,3,3,3,2,3,2,2,2,2,2],[3,0,2,2,2,3,2,3,1,1,1,1],[3,2,0,2,2,1,2,1,3,3,1,1],[3,2,2,0,2,1,2,1,1,1,3,3],[3,2,2,2,0,3,3,2,3,2,3,2],[2,3,1,1,3,0,2,3,2,1,2,1],[3,2,2,2,3,2,0,3,2,3,2,3],[2,3,1,1,2,3,3,0,1,2,1,2],[2,1,3,1,3,2,2,1,0,3,2,1],[2,1,3,1,2,1,3,2,3,0,1,2],[2,1,1,3,3,2,2,1,2,1,0,3],[2,1,1,3,2,1,3,2,1,2,3,0]]
witnesses = [[0,18,24,10,7,20,25,1,15,13,3],[0,7,11,13,20,30,3,10,25,6,21],[0,7,11,13,10,30,25,20,3,6,21],[0,7,11,13,10,30,25,6,21,20,3],[0,7,11,13,18,14,9,24,5,3,20],[0,7,11,13,25,14,18,22,5,3,20],[0,7,11,13,14,9,18,5,24,20,3],[0,7,11,13,14,18,25,5,22,20,3],[0,7,11,13,21,26,14,9,18,3,24],[0,7,11,13,14,9,21,26,18,24,3],[0,7,11,13,19,28,14,9,5,24,20],[0,7,11,13,14,9,19,28,24,5,20]]
for i,L in enumerate(witnesses):
    I=[j for j in range(12) if j!=i]
    assert all((L[a]^L[b]).bit_count()>=R[I[a]][I[b]]
               for a,b in combinations(range(11),2))
A={}
nodes=0
def extend(D,i,c):
    D=[set(x) for x in D]
    D[i]={c}
    for j in range(len(D)):
        if j!=i:
            D[j]={d for d in D[j] if (c^d).bit_count()>=R[i][j]}
            if not D[j]: return None
    return D
def dfs(D):
    global nodes
    nodes+=1
    if len(A)==len(D): return True
    i=min((i for i in range(len(D)) if i not in A),key=lambda i:len(D[i]))
    for c in sorted(D[i]):
        A[i]=c
        U=extend(D,i,c)
        if U is not None and dfs(U): return True
        del A[i]
    return False
i,j=next((i,j) for i,j in combinations(range(12),2) if R[i][j]==3)
D=extend([set(range(32)) for _ in W],i,0)
A[i]=0
for c in (7,15,31):
    A[j]=c
    U=extend(D,j,c)
    assert U is None or not dfs(U)
    del A[j]
assert nodes==11856
```

The exact matrix is generated with the phase menu in the six-coordinate source by taking the minimum over both words' vector lists; the [product factorization](https://github.com/eliottcassidy2000/math/blob/27e9074d38811e918273842ece9ac33865095e6a/research/erdos-1440-erasure-checksum-product-graph-and-optimal-coloring-census.md) concerned distance one alone and is not enough for this mixed-fault test. This distinction is why just a triangle count cannot establish this obstruction.
