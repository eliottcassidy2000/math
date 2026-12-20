# Which high edit joins survive the full fence inventory?

In [Euler's inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md), weights 3 and 10 have two possible prime sets each. Now include all edges of an optimal tree, but remember only the total edit count per named prime. This recovers the weight-10 choice, but in general cannot recover weight 3.

The [61-fence replay](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) gives weight-2 mover union {37,41,47,53,61,67,71}. Thus the aggregate 31-count is 1 from the fixed weight-8 join, plus the indicator of the weight-10 option that edits 31. Likewise the 17- and 23-counts are 2 and 3 plus that same indicator.

For weight 3, its alternatives replace a 61 edit with a 71 edit. In the full 24-chart use transpositions a=(41,61) and b=(41,71). Their alternating length-six cycle is simple because ab has order 3. Remove one edge e_a of the first type and extend the remaining path to a spanning tree. Exchange an edge e_b of the second type from that path for e_a. This gives two valid full-chart trees, and the exchange adds one 61 edit and removes one 71 edit. Pair the tree containing e_b with the high option editing 61, and the tree containing e_a with the high option editing 71. By the [independent Kruskal decomposition](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md), every other choice can stay fixed. The resulting complete inventories are identical, but the high named join differs.

This is a concrete non-injectivity certificate for edit aggregation, not failure of the independent law for named joins. The [weighted S4 law](https://github.com/eliottcassidy2000/math/blob/6d76ff016fa19be3bc525ad2e4a050d89f772599/research/hardy-gilbreath-full-fence-prime-count-binomial-law.md) gives the general full-chart counting polynomial. The present result does not refer to actual prime starts.

Append to the original census to check the low mover union:
```js
const movers=new Set;
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(D[i][j]===2)
 for(let k=0;k<P.length;k++)if(A[i][k]!==A[j][k])movers.add(P[k]);
if([...movers].sort((a,b)=>a-b).join()!=="37,41,47,53,61,67,71")
 throw Error("moving prime set");
```
