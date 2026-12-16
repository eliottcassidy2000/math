# The exact Fano triple deadline for arbitrary tap lengths

This extends the [arithmetic-progression deadline](https://github.com/eliottcassidy2000/each-problem/blob/3d5e00b49315a2bca03fe5c8baa520e0dbd5f0e0/rh/witt-fano-three-channel-first-triangle-deadline.md) in the characteristic-two, three-channel, named seven-tap chart. Use the common grading in which a triangle's degree is the sum of its three marked tap lengths. Let w1≤…≤w7 be arbitrary positive lengths.

**Exact maximum first-triangle degree:** `min(w1+w2+w6, w1+w3+w5, w2+w3+w4)`. The same named order pattern attains the maximum for *every* nondecreasing weight list. In particular the last pair can precede the first wrong triple iff w6+w7 is strictly less than each of these three expressions. This is a finite chart statement, not an RH estimate.

## Three universal bounds and a common sharp chart

Mark ranks 1,…,7 and compare triples componentwise after sorting. Any chart contains some directed triangle at most 234, because the first four vertices cannot be transitive (the three outneighbors of every vertex form a cycle). It contains a triangle at most 126, since the pair 1,2 lies in two directed triangles and at most one of their other vertices can be 7.

For the third bound, take the two cyclic shores of vertex 1. Each has three vertices. The cross contacts that **do not** give a directed triangle with 1 form a perfect matching between the shores: an outneighbor of 1 beats two vertices on the opposite shore and loses to the third by outdegree 3, and the corresponding statement for the inneighbor gives one safe partner on that side too. If 2 and 3 are on opposite shores and match safely, any further vertex makes a triangle with 1 and one of them; if they do not match, 123 itself is a triangle. If 2 and 3 are on the same shore, at least one of 4,5 is on the other shore, and cannot be a safe partner for both. Thus some triangle is componentwise at most 135 in all cases.

On the binary representative with forms (1,3,6,7,4,5,2), order the nonzero points as (1,2,4,6,5,3,7). Its componentwise-minimal triangle triples are exactly 126,135,234, checked by the binary inner products. Hence it simultaneously attains the three bounds for arbitrary lengths.

## How many choices attain the bound?

Here is the full census of the componentwise-minimal rank triples (there are 5,040 named orders):
```
123                 2016
124                 1512
125,134              672
125,234              336
126,134              336
126,135,234          168
```
In particular when the lengths are strictly increasing, there are exactly 168 optimal orders except in the following disjoint cases, where there are 504:
- w1+w5 ≥ w3+w4, when the added type is {125,234};
- w2+w6 ≤ w3+w4, when the added type is {126,134}.

For the first additional type, only 234 can tie the optimal bottleneck, and 125 must be no smaller than 234, which gives the first inequality. For the other additional type only 126 can tie, and 134 must be no smaller than 126, giving the second. Every other type is strictly dominated at each of the three upper bounds. The two conditions cannot both happen because w1+w5<w2+w6. This explains why the arithmetic progression always gives 168 but arbitrary spacings need not. 168 is a named-order count, not a claim that the full Fano collineation group acts simply transitively on these orders of a fixed orientation.

Exact census replay:
```python
from itertools import permutations,combinations
from collections import Counter
f=(1,3,6,7,4,5,2)
ans=Counter()
for q in permutations(range(1,8)):
    T=[]
    for i,j,k in combinations(range(7),3):
        e=[(f[q[a]-1]&q[b]).bit_count()%2
           for a,b in ((i,j),(j,k),(k,i))]
        if e[0]==e[1]==e[2]: T.append((i+1,j+1,k+1))
    keep=tuple(a for a in T if not any(
        b!=a and all(i<=j for i,j in zip(b,a)) for b in T))
    ans[keep]+=1
print(ans)
```
