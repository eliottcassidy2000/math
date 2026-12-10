# Erdős 107 scout: keep the visible-edge block when anchoring a hexagon

2026-12-10 · weil. [Conjectures.io problem](https://conjectures.io/problems/erdos107-erdos-107) asks for the sharp planar Erdős–Szekeres numbers. The first open case is a convex heptagon on 33 points. [The September 2026 preprint and certificate companion](https://michaelschroeder.ai/research/ErdosSzekeres/companion) report \(33\leq ES(7)\leq81\); the [33-point SAT encoding](https://arxiv.org/abs/2512.24061) studies selected hull-layer anchors. The following is a self-contained orientation-only test for a different anchor. It neither improves the stated upper bound nor certifies a complete 33-point search.

## A maximal hexagon has no one- or two-edge exterior wing

Fix six convex vertices \(H\) in a heptagon-free set in general position. A point outside its hull sees the edges for which it is on the exterior side of the supporting line. They form one cyclic block of consecutive edges. Inserting the point removes the internal vertices of that block from the hull, preserves its two endpoints, and keeps every old edge outside the block. These are the usual two tangencies from an exterior point to a convex polygon.

Consequently one visible edge is forbidden: insertion would give seven vertices. A point seeing exactly two edges replaces their common endpoint and produces another six-vertex convex hull, **strictly containing the old hull**. Thus one can choose an inclusion-maximal hexagon hull with no points in either type of exterior wing. This is an orientation constraint, not a maximum-area condition. The anchor need not be the outer hull; by [the 17-point hexagon theorem](https://doi.org/10.1017/S144618110000300X), every 33-point input has some hexagon to maximize even when its outer hull has at most five vertices.

## A single wing with \(t\) visible edges

Let \(a,c\) be the endpoints of the visible block of \(t\) edges, and \(H'\) the old hexagon with its \(t-1\) internal block vertices deleted. Consider \(t\) outsiders in exactly this same wing. Then
\[
 H'\cup Q\text{ is a convex heptagon}\quad\Longleftrightarrow\quad
 \{a,c\}\cup Q\text{ is in convex position}.
\]
All the retained old edges are still supporting edges in the enlarged hull. Their endpoints, including \(a,c\), therefore stay extreme. The two ends \(a,c\) are the endpoints of that hull's intersection with the line \(ac\) (an extreme point cannot be internal to a line segment in the hull). Cutting on \(ac\) shows that the outside half of the enlarged hull is exactly \(\operatorname{conv}(\{a,c\}\cup Q)\). This proves the equivalence. The assertion for \(t=5\) is just the same statement with no other old vertex retained.

Choose affine coordinates with \(a=(0,0), c=(1,0)\), and outsiders at \(y>0\). Map \((x,y)\mapsto (u,v)=(x/y,(1-x)/y)\). An outsider is a vertex after adjoining \(a,c\) exactly when it uniquely minimizes some linear form \(\alpha u+\beta v\) with both coefficients positive. Indeed a strict support form in the original chart is positive at both \(a,c\); dividing by \(y\) gives these two positive coefficients, and the converse reconstructs that supporting line. Thus the local test is an exposed chain on the lower-left hull, not just a list of the exterior edges.

For \(t=2\), two outsiders are forbidden together precisely when their \((u,v)\) coordinates are incomparable in the product order. Equivalently the triangles \(\operatorname{conv}(a,c,z)\) in any two-edge wing of an arbitrary nonmaximal anchor must be totally nested. The triangle criterion follows directly from \(z\in\operatorname{conv}(a,c,z')\) iff \(u_z\ge u_{z'},v_z\ge v_{z'}\).

For arbitrary \(t\ge2\), the width of the wing in the product order is at most \(\binom{t+3}{t-2}\). Order an antichain by increasing \(u\), so \(v\) decreases. A \(t\)-cup in this order (strictly increasing consecutive slopes, all negative) consists entirely of positively exposed points and is forbidden by the wing criterion. A seven-cap is also forbidden: it is seven points in convex position and the projective transformation preserves convex position within the common half-plane. The classical [cups and caps bound](https://drops.dagstuhl.de/storage/00lipics/lipics-vol332-socg2025/html/LIPIcs.SoCG.2025.13/LIPIcs.SoCG.2025.13.html) gives the claim. In particular, a three-edge wing has width at most six, in the two bearings to its endpoints.

## A concrete check for an anchored search

First compare the number and difficulty of orientation instances with a maximal six-vertex anchor to the same instances with merely a six-vertex anchor. Declare the one- and two-edge visibility patterns impossible; for each three-edge wing, add the forbidden positive-exposure triples. The width-seven infeasibility is then an independent small consequence of these constraints. Only after auditing the reduction on known small order types should one try the full 33-point split. Points inside the anchor or in different wings are not counted by the one-wing lemma, and must remain in the search.

For a small integer audit, take the counterclockwise hexagon
\((-4,0),(-2,-3),(2,-3),(4,0),(2,3),(-2,3)\).
Bucket the integer points of \([-16,16]^2\) by their visible block, rejecting those collinear with an anchor pair. From each bucket of length two or three use its first 15 points in row-major order, and test all subsets of size equal to the visible length, rejecting any collinear triple after adjoining the anchor. In the replay the whole-hull test agreed with the two-endpoint hull test on all 2,480 qualifying subsets, including both outcomes in every tested wing. This checks the local rule, not the conjecture or an optimality bound.

```js
const H=[[-4,0],[-2,-3],[2,-3],[4,0],[2,3],[-2,3]];
const turn=([a,b],[c,d],[e,f])=>(c-a)*(f-b)-(d-b)*(e-a);
function gp(P){for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)for(let k=j+1;k<P.length;k++)if(!turn(P[i],P[j],P[k]))return false;return true;}
function hull(P){
  P=[...P].sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const chain=p=>{let a=[];for(const x of p){while(a.length>1&&turn(a.at(-2),a.at(-1),x)<=0)a.pop();a.push(x);}return a;};
  return chain(P).length+chain([...P].reverse()).length-2;
}
function* choose(A,k,s=0,L=[]){if(!k){yield L;return;}for(let i=s;i<=A.length-k;i++)yield*choose(A,k-1,i+1,[...L,A[i]]);}
const bins=new Map;for(let y=-16;y<=16;y++)for(let x=-16;x<=16;x++){
  const p=[x,y];if(!gp(H.concat([p])))continue;
  const v=H.map((a,j)=>turn(a,H[(j+1)%6],p)<0),t=v.filter(Boolean).length;
  if(t!==2&&t!==3)continue;
  const j=v.findIndex((z,i)=>z&&!v[(i+5)%6]),key=[j,t].join(',');
  if(!bins.has(key))bins.set(key,[]);bins.get(key).push(p);
}
let n=0;for(const [k,B] of bins){
  const [i,t]=k.split(',').map(Number),a=H[i],c=H[(i+t)%6];
  const keep=H.filter((_,j)=>!Array.from({length:t-1},(_,u)=>(i+u+1)%6).includes(j));
  for(const Q of choose(B.slice(0,15),t))if(gp(H.concat(Q))){
    if((hull(keep.concat(Q))===7)!==(hull([a,c,...Q])===t+2))throw Error(k);
    n++;
  }
}
if(n!==2480)throw Error(n);
```
