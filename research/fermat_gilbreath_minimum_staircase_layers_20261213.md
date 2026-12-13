# Exact layer number for the first 1,000 consecutive-prime half-gaps

This follows the [one-layer impossibility and odd-product color law](https://github.com/eliottcassidy2000/math/blob/32066fa9950e5a15bcc69a9ef3ec3dc3e448f723/research/fermat_gilbreath_disjoint_staircase_and_odd_product_bridges_20261213.md). Allow overlap across layers, but not within a layer. Each full-input tile still has to satisfy the same outer boundary. Four layers are necessary and sufficient on the first 1,000 half-gaps (primes 3 through 7933) for the **weak** triple roof x≥3t. For the **strict** unit roof x>t the exact answer is two. A strict triple roof cannot cover orange cells already on x=3t, regardless of layer count.

## Certificate
At the triple roof, the actual orange intervals [21,28], [22,29], [23,30], [24,32] are pairwise overlapping. No pair can fit inside one legal tile: even the three successive hulls fail, since 21<3·8, 22<3·8, and 23<3·9. Monotonicity then excludes the other pairs. They require four distinct layers. For the strict unit roof, the overlap chain in the preceding proof already requires two. The following complete upper witnesses list (left,right,layer):
```python
weak_three = [[2,2,1],[4,4,1],[6,8,1],[8,10,2],[12,16,1],[17,20,1],[21,28,1],[22,29,2],[23,30,3],[24,32,4],[30,36,1],[37,48,1],[45,60,2],[55,73,1],[74,97,1],[96,125,2],[118,157,1],[151,200,2],[198,258,1],[255,340,2],[334,445,1],[441,588,2],[580,772,1],[770,999,2]]
strict_one = [[2,2,1],[4,6,1],[7,12,1],[13,20,1],[21,41,1],[39,74,2],[75,146,1],[140,279,2],[274,547,1],[537,999,2]]
from math import isqrt
P=[n for n in range(3,7934,2) if all(n%d for d in range(2,isqrt(n)+1))]
assert len(P)==1001 and P[-1]==7933
a=[(v-u)//2 for u,v in zip(P,P[1:])]
O=[]
for t in range(1000):
    O.extend((i,i+t) for i,h in enumerate(a) if h>=2)
    a=[abs(x-y) for x,y in zip(a,a[1:])]
assert len(O)==4940
assert all((i,j) in O for i,j in [(21,28),(22,29),(23,30),(24,32)])
for s,strict,tiles in [(1,1,strict_one),(3,0,weak_three)]:
    assert all(a>=s*(b-a)+strict for a,b,k in tiles)
    assert all(k!=l or b<c or d<a
               for j,(a,b,k) in enumerate(tiles) for c,d,l in tiles[j+1:])
    assert all(any(a<=i and j<=b for a,b,k in tiles) for i,j in O)
```

## An exact finite solver
Delete required intervals contained in any other required interval. The remaining intervals (L_i,R_i) increase strictly in both coordinates. Given any legal cover, delete its redundant contained tiles and sort the remaining tiles by left endpoint; their right endpoints then also increase strictly. Assign each required interval to the first containing tile. These assignments are weakly increasing in the tile order: if an earlier requirement were assigned later than a following requirement, the earlier tile would start far enough left (it starts no later than the later tile) and end far enough right (it covers the following requirement's larger endpoint). This is impossible by first assignment. Thus some optimum is a division of the ordered maximal requirements into contiguous blocks. Replace each block's assigned tile by its hull. Shrinking a legal tile cannot violate the roof or create an intersection.

The hull of block i..j is [L_i,R_j]. For k layers, when adding a block starting at i, it suffices that the end of the block k places back is strictly below L_i. Because tile starts and ends increase, this is exactly the condition that at most k intervals coexist; assigning any freed layer greedily then realizes the cover. A finite dynamic program tests all block ends and remembers the last k ends. This is purely geometric and does not equate layer labels with arithmetic square/product colors. For the infinite positive-slope version, the compactness criterion in the first note still applies. The first 1,000 gaps do not supply a uniform k on all consecutive primes.
