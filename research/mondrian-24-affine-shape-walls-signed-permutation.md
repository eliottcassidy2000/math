# Mondrian-24 affine shape walls as a signed-permutation sweep

Scope: the marked layout in the source, not a new global lower bound on the number of tiles.

## All diagonal rescalings of any fixed equal-area layout

Let the primitive fixed layout have pairwise distinct widths \(w_i\), common area \(A\), heights \(A/w_i\). Scale coordinates by positive factors \(u,v\) and put \(r=u/v\). A tile is square exactly at \(r=A/w_i^2\). Two distinct tiles become congruent up to a quarter-turn exactly at \(r=A/(w_iw_j)\), by comparing \(uw_i\) with \(vA/w_j\). Unrotated congruence cannot appear when widths are distinct. If two widths were equal, no diagonal scaling would separate their shapes. Primitive coordinate lattices require integer \(u,v\); every positive rational ratio is attainable. The full rectangular boundary remains covered under invertible scaling.

Put \(\lambda_i=\log w_i+\tfrac12\log(r/A)\). The unoriented aspect ratio is \(\exp(2|\lambda_i|)\). Its shape-order chambers are therefore precisely the pullback of the signed-permutation (type \(B_n\)) arrangement \(x_i=0,\ x_i=\pm x_j\) along one marked affine line. The minus-difference walls \(x_i=x_j\) are never encountered, because the widths are distinct. The line crosses the remaining \(n(n+1)/2\) hyperplanes with multiplicity. A simultaneous wall consists of disjoint pairs, and possibly a singleton square: for each width there is at most one partner \(w_j=A/(rw_i)\). The corresponding reflection normals are pairwise orthogonal and the wall updates commute. Thus the 24 tile labels do not carry a regular action of a group of order 24; the **actual action** on the shape-order information is the signed-permutation wall-crossing law.

For the restricted subfamily \(r\) a rational square, an unordered pair appears exactly when the square classes of \(w_i,w_j\) have product \([A]\). If \(A\) is nonsquare this is a fixed-point-free involution on the width square classes, so potential collisions across that subfamily form a disjoint union of complete bipartite graphs. This is a second, arithmetic quotient of the same wall catalogue, not the criterion for unrestricted rational ratios.

## Exact fingerprint for the source coordinates

[Slaughter's coordinate file](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv) has primitive axis divisors 1 and 2. The primitive dimensions are 16,128 × 6,600 and the primitive tile area is 4,435,200, of square class 77. Work with the source tile IDs.

- The 300 indexed potential defects occupy **262 distinct ratios**, all rational. The multiplicity histogram is 228 singleton walls, 30 double walls, 4 triple walls. Thus the complement within r>0 has 263 open chambers.
- The four triple walls are **4/7, 12/35, 3/7, 11/28**. All are three disjoint rotated pairs. There are also two double walls where a square and a rotated pair occur together, at 11/7 and 11/112.
- At r=1, the two rotated pairs are (1,11) and (2,18). At r=2, (4,14) collides. At r=1/2 there is no defect. These are the two ways to choose axis-scale product 2; only one passes. The square canvas forces r=275/672, not a wall; it is reached at (u,v)=(275,672), giving side 4,435,200.
- Only seven defective ratios are rational squares: 1, 9/4, 9/64, 1/16, 9/256, 16/9, 25/16. With the 15 represented width square classes, the nontrivial potential-pair components are a single edge, a two-edge star, a three-edge star, and another two-edge star. There are eight pairs on those seven square ratios, and no square tile there.
- An affine automorphism preserving the rectangle either preserves the axes or swaps them. The first type preserves each width; it fixes each tile setwise and cannot reflect the layout (a reflection of a rectangle no longer fixes every tile, since e.g. tile 1 does not have its center on either median). For the second type, conjugate by the displayed normalization to a square. There the 24 tiles are pairwise noncongruent, and an axis swap cannot preserve any nonsquare individual tile. So the complete affine symmetry group of the marked geometric tiling is trivial.

The minimum-piece statement and its proof scope are in the [source report](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/tree/1560b50294a73f1dab4d3aaaf141dafbf181c64a); the ratio census and affine criterion above do not rerun the global graph exclusion.

Three archive sources that prompted retaining the action, the ratio, and the edge tags: [Sylow/Hall equivariance obstruction](https://github.com/eliottcassidy2000/math/commit/b9aac7f88921f2bf18f060fccc8fc5ed80db56a5), [Catalan–elliptic carry and sign audit](https://github.com/eliottcassidy2000/math/commit/a518aabf4120d2c4e3db1f93374f50d22c256d7e), and [nested cut/cycle tile space](https://github.com/eliottcassidy2000/math/commit/549b9e0df61ecf3b6f48bb688f9f5ad99eb2ee79).

## Integer replay

```js
const w=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960], A=4435200;
function gcd(a,b){return b?gcd(b,a%b):a;}
const M=new Map();
for(let i=0;i<w.length;i++)for(let j=i;j<w.length;j++){
  let b=w[i]*w[j], g=gcd(A,b), k=[A/g,b/g].join("/");
  if(!M.has(k))M.set(k,[]);
  M.get(k).push([i+1,j+1]);
}
const H={}, squares=[];
for(const [k,p] of M){
 H[p.length]=(H[p.length]||0)+1;
 if(k.split("/").every(x=>Number.isInteger(Math.sqrt(+x))))squares.push([k,p]);
}
console.log({walls:M.size,H,triples:[...M].filter(([,v])=>v.length===3),squares,
             primitive:M.get("1/1"),twiceHorizontal:M.get("2/1"),twiceVertical:M.get("1/2"),canvasSquare:M.get("275/672")});
```
