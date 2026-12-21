# The injective K3,3 labeling loses at least twelve common minors

This addresses the compatibility question in the [two-matroid bound](https://github.com/eliottcassidy2000/math/blob/fd04ff2f4b2b78b2aab9387da315f9c24921d673/research/hadamard-gilbreath-k33-two-matroid-torsion-bound.md) for the injective subclass, where all nine routes use distinct undirected label pairs. Then the label graph is K5 minus one edge; by renaming labels use any specified missing edge.

For every bijection between the nine K3,3 edges and the nine label edges, at most **63 of the 126 four-edge subsets** are simultaneously:
1. complements of spanning trees of K3,3;
2. spanning trees of the label graph.

The bound is sharp as a support count, with 216 maximizing bijections for fixed labeled graphs. This does not assert that the signs of the 63 minors can all align. Separate counts of the two kinds of basis give 81 and 75.

In particular, at equal route weights and total weight S, every oriented injective labeling gives absolute determinant at most 63 S^4/9^4 = 7 S^4/729, below the planar extremum 3 S^4/256. The same proof gives a quantitative neighborhood: if every route weight is at most S/9 times (2187/1792)^(1/4), then the determinant cannot exceed the planar benchmark. Indeed 63 times the fourth power of that weight bound is exactly the benchmark. This leaves more uneven weights and noninjective labelings open.

## Exact finite replay

Fix lexicographic edge order on both graphs; the missing label pair is (3,4). A four-subset is tested directly by union-find. The enumeration has only 9! bijections and uses no determinant signs or floating point.

```python
from itertools import combinations, permutations
P = [(i,j) for i in range(3) for j in range(3,6)]
Q = list(combinations(range(5),2))[:-1]
subs = list(combinations(range(9),4))
def tree(edges,n):
    parent = list(range(n))
    def root(x):
        while x != parent[x]:
            x = parent[x]
        return x
    for i,j in edges:
        x,y = root(i),root(j)
        if x == y:
            return False
        parent[x] = y
    return True
C = [s for s in subs if tree([P[i] for i in range(9) if i not in s],6)]
R = {sum(1<<i for i in s) for s in subs if tree([Q[i] for i in s],5)}
assert (len(C),len(R)) == (81,75)
hist = {}
for p in permutations(range(9)):
    b = [1<<p[i] for i in range(9)]
    n = sum(b[i]+b[j]+b[k]+b[l] in R for i,j,k,l in C)
    hist[n] = hist.get(n,0)+1
assert max(hist) == 63 and hist[63] == 216
```

A witnessing bijection in zero-based indices is 0,2,5,3,1,7,6,8,4. This enumerates finite route-label support, not prime realization.
