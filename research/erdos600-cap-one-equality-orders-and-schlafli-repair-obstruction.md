# The cap-one equality orders and the 27-vertex repair obstruction

The atlas's [Petersen six-letter repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-six-letter-repair-templates.md), [one-triangle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-sheet-agreement-and-paid-book-repair.md), and [book-cap loss register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-cap-repair-loss-ledgers-and-parity.md) distinguish repairing a fixed host from improving a genuine extremizer. For the 15 and 27 registers that distinction can be settled at cap one by a global count.

## Exact cap-one extremality at 3, 9, 15 and 27

Write F_b(n) for the maximum edge count with every edge in at least one and at most b triangles. At cap one, every triangle T can meet any outside vertex at most once; otherwise a second triangle would use an edge of T. Thus sum_{v∈T}d_v≤n+3. Each vertex is in d_v/2 triangles and there are m/3 triangles, giving
```
sum_v d_v²/2 ≤ (n+3)m/3,     m ≤ n(n+3)/6.
```
The exact missed-incidence count (an outside vertex adjacent to none of the triangle) is (n+3)m/3 minus sum d_v²/2. Thus the same bound records both degree variance and the missed point-triangle incidence, not just aggregate edge count.

For equality at positive n we need regular degree k=(n+3)/3 (even), and each point outside any triangle meets one vertex of it. Write k=2(t+1), n=6t+3. For any nonadjacent x,y, every triangle through x supplies exactly one neighbor of y, in a different pair of the link matching. Hence the graph is strongly regular with parameters (6t+3, 2t+2, 1, t+1). Equivalently the local triangles are the lines of a generalized quadrangle with three points per line. For t=0 the equality case is K3. For t≥1 the two eigenvalues orthogonal to the constants are 1 and −(t+1). Their multiplicities follow from the dimension and trace: for the latter, g=8−12/(t+2). Thus t is 1,2,4, or 10. At t=10 the putative 63 vertices embed as a two-distance set in R^7, contradicting the absolute bound 7·10/2=35: project onto the g-dimensional negative eigenspace, giving identical diagonal squared norms and two distinct off-diagonal inner products, neither equal to the diagonal (the projector is (A−I−(k−1)J/n)/(−t−2)). For each vertex the quadratic in its inner product vanishing at the two off-diagonal values separates its point from every other; these polynomials are independent on the sphere, where the dimension of degree-at-most-two polynomials is g(g+3)/2.

All four orders occur: K3, the 3×3 rook graph, the completed Petersen host KG(6,2), and the 27-line intersection graph (the complement of the Schläfli graph). Thus F_1(3),F_1(9),F_1(15),F_1(27) are respectively 3,18,45,135, and these are the only positive orders attaining the quadratic upper bound. The small strongly regular parameters and classifications are classical; see [Brouwer's 15-point model](https://aeb.win.tue.nl/drg/graphs/GQ22.html) and the [27-point graph table](https://aeb.win.tue.nl/drg/graphs/srg/srgtab1-50.html). In particular the previous 48-edge repaired fifteen now gives an actual F_2(15)−F_1(15)≥3, not just an improvement of a convenient host.

## No improving trade on the 27 with four or fewer deletions

In the 27-line intersection graph, old edges have one common neighbor and old nonedges have five. Every inserted old nonedge xy therefore needs at least three **distinct common neighbors** removed by the deletions. These are necessarily former neighbors incident to deleted edges at x or y. Deleting both spokes of one wedge counts only once.

With at most two deletions there is no candidate. If three or more deleted edges form a star at z and at most four edges are deleted, every insertion must meet z: a nonedge disjoint from z can lose at most one common neighbor through the star, and at most one through the extra deletion. But the three deleted spokes belong to at least two different original triangles at z, each with an opposite old edge now left unsupported. The extra deletion can remove at most one such opposite edge. If all added edges meet z, any such surviving opposite edge cannot be re-covered: its old witnesses were unique, and restoring its triangle through z would require reinserting an old deleted edge, which by definition is not in the set of inserted old nonedges.

For the remaining cases the deletion graph has maximum degree two. With three deleted edges, a triangle, a path on four vertices, a two-edge path plus one edge, or three independent edges supplies at most two pairs of nonadjacent endpoints with at least three distinct deletion neighbors. With four edges, the cases other than a triangle plus an edge and two disjoint two-edge paths are: a four-cycle (0 candidate pairs), a four-edge path (3), a three-edge path plus an edge (4), one two-edge path plus two edges (4), or four independent edges (0). These elementary counts count distinct deletion neighbors, and allow some impossible candidates, so they are upper bounds.
- Triangle plus edge: each end of the extra edge is adjacent in the old graph to exactly one vertex of the triangle, so at most two of the three cross pairs at each end are old nonedges. Only these can lose three wedges.
- Two disjoint two-edge paths: only the two centers as a pair or a center with an opposite leaf can reach the budget (at most five candidates). If the centers are adjacent then their pair is unavailable. Otherwise a center and an opposite leaf cannot use that leaf's deleted edge, because the other center is not an original common neighbor. So there cannot be five candidates.

Consequently no trade with at most four deletions gains an edge on this actual cap-one extremizer. This is a lower bound, not an improving witness at five deletions and not an assertion about F_2(27).

## Why the fifteen patch cannot be copied into the 27 as a closed patch

Use the classical [double-six presentation](https://www.math.rug.nl/~top/potop.pdf#page=2): labels a_i,b_i,c_ij for distinct i,j∈[6]. The c_ij alone induce the Petersen fifteen KG(6,2). For each pair of c-labels sharing a letter i the **extra** common neighbors outside the fifteen are exactly a_i,b_i. In a [maximum cyclic 15-vertex patch](https://github.com/eliottcassidy2000/math/commit/76015230bacc2ef6211b58c49b33a5ca8b2f2c7d), each of the six new edges already has two pages inside. Each of the three chosen letters is shared by two new edges from its anchor. Keeping the repaired interior forces removing at least one boundary edge at a_i and at least one at b_i for each of those three letters, so at least six additional boundary deletions. Removing just the links from a_i,b_i to its anchor reaches that lower bound **for removing these exterior wedges**, but need not give a legal completion because old supports can disappear. In particular no such maximal interior patch is net improving if only exterior deletions are permitted. Contrast the [subfield-local determinant packing](https://github.com/eliottcassidy2000/math/commit/0d97a60adb241be1d6608295604bb7594def86b4), where changed edges have no extra exterior wedges. The obstruction is a real external register, not a dimension mismatch alone.

## Replay for the small carriers

```js
const P=Array.from({length:6},(_,i)=>i), V=[];
for(let t=0;t<2;t++)for(const i of P)V.push([t,1<<i]);
for(const i of P)for(const j of P)if(i<j)V.push([2,(1<<i)|(1<<j)]);
const G=V.map(([t,x],i)=>V.map(([s,y],j)=>{
 if(i===j)return false;
 if(t===2&&s===2)return !(x&y);
 if(t===2||s===2)return Boolean(x&y);
 return t!==s&&x!==y;
}));
const Q=G.map((a,i)=>i).slice(12);
for(const [S,k,mu] of [[Q,6,3],[G.map((_,i)=>i),10,5]]){
 for(const i of S){
  if(S.filter(j=>G[i][j]).length!==k)throw Error("degree");
  for(const j of S)if(i!==j&&S.filter(x=>G[i][x]&&G[j][x]).length!==(G[i][j]?1:mu))
     throw Error("codegree");
 }
}
```
