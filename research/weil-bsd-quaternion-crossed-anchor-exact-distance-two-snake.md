# An exact crossed-anchor repair at distance two

Retain the crossed-anchor bank from [Euler's mixed-triangle construction](https://github.com/eliottcassidy2000/math/blob/f1990a958bc50e6d7fdc976036c6569f93db3e63/research/euler-bsd-quaternion-distance-k-minimum-mixed-bank.md): choose d anchor roots and d anchor leaves, keeping all mixed triangles based on an anchor root or on an anchor leaf in the corresponding triangle type. Let k be the number of roots and m≥k the number of leaves. Assume 2≤d≤k. There are N=(k−d)(m−d) cross signs not attached to either anchor set.

**Theorem.** For d=2 and N>0, exactly N+1 extra distinct mixed triangles are needed to retain switching-class distance 2 while keeping the crossed-anchor bank. The total is 2[binom(m,2)+binom(k,2)]+N+1. This is optimal conditional on retaining that bank, not among all choices of base queries. In particular [Euler’s simultaneous prime-shore redistribution](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/research/euler-bsd-quaternion-intermediate-mixed-bank-sharp-prime-shores.md) can attain the smaller global lower bound by changing the base. All optimal repairs are Hamilton cycles on the hidden cross signs plus a ground vertex, with the possible two-parallel-edge cycle if N=1.

## The single grounded graph

Gauge the star of one anchor root to zero. Treat each hidden cross sign as one vertex (nonanchor root, nonanchor leaf), and contract every other cross sign to ground. An added mixed triangle whose two cross signs are both hidden gives their XOR after subtracting its same-shore sign. If exactly one is hidden it joins that sign to ground; if neither is hidden it gives no edge. Distinct triangles can give parallel ground edges. Edges between hidden vertices are precisely rook moves on the hidden rectangle: two signs in the same row share a root, and two in the same column share a leaf.

**Exact cut criterion for d≥2.** Changing just the hidden cross signs in any nonempty subset avoiding ground leaves every base report unchanged. The extra reports that change are exactly those crossing the cut. Thus every such cut must have size at least d.

Conversely, suppose two assignments differ on fewer than d reports in total. Their base reports recover all leaf signs and all cross signs at anchor roots, by the d disjoint tetrahedral estimates through the anchor leaves and then the anchor roots. Hence these signs have zero difference in the gauged chart. At an anchor leaf h, the differences on triangles using the gauged root a or another anchor root a′ and a nonanchor root b are respectively
```
(a,b,h): u_b(h),
(a′,b,h): v_b + u_b(h),
```
where v_b is the change on the root-root edge a′b. If v_b≠0, at least one of the two reports differs at every one of the d anchor leaves, a contradiction. This holds for each a′≠a. If an anchored cross difference u_b(h) is nonzero, all d reports at that leaf using an anchor root and b now differ, again impossible. Finally each root-root edge between nonanchor roots is protected by its d anchor-leaf tests. Thus only the hidden cross signs can differ. The repair reports are then exactly their ground-anchored cut. This argument does not assume the raw anchor reports are individually error-free.

## Distance two: one cycle replaces the row-by-row repairs

Take a row-by-row snake through the hidden rectangle, alternating direction, so each consecutive pair is a rook move. Join its first vertex to ground through the first anchor leaf and its last through the second anchor leaf. There are N+1 edges and no bridge, including when a single vertex has two distinct ground edges. A connected multigraph without bridges on N+1 vertices requires at least N+1 edges. Equality forces degree two at every vertex, so the repair is precisely a cycle. A root-edge flip still changes exactly two measured signs if an edge not used for a snake column move is chosen; in particular the edge between the anchor roots never appears in an added triangle.

## Cleaner per-row upper bound at any intermediate distance

A row-separable scheme uses only one-root/two-leaf additions and keeps each nonanchor root in a separate row graph with its own ground. Put s=m−d. A row has s hidden signs and a ground. The minimum row additions in this restricted design are
```
0                                  if s=0,
d s − binom(s,2)                    if 1≤s<d,
ceil(d(s+1)/2)                     if s≥d .
```
For s≥d use the [cycle-power and antipodal construction](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) on s+1 vertices, mapping each ground incidence to a measurement using an anchor leaf. The degree bound is sharp. For s<d use all hidden pairs, and for every hidden vertex add d−s+1 parallel ground edges using distinct anchor leaves. A set of j hidden vertices has cut size j(d−j+1)≥d. The sum of hidden degrees minus the number of internal edges gives the matching lower bound. This prices row-separable repair only; the distance-two snake shows that globally sharing ground across rows can save more.

## Scope and replay

The use of a rooted gauge, actual (not inferred) edge connectivity, and an odd/even distinction in graph repair relates to three archived mechanisms: [rooted K₄ observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), [mixed panels on a retained support](https://github.com/eliottcassidy2000/math/blob/64b830a7de6d3f2743d11c81a8701842e667389a/research/weil-gilbreath-66-dual-lift-ternary-noisy-gap-panel.md), and [unsigned-incidence odd cycles in the Paley trace repair](https://github.com/eliottcassidy2000/math/blob/19121b25b78d3273e07dcd012cac430e89f2b7d5/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md). The parity distinction in the last example concerns a different matrix: there an odd cycle is invertible; here a cycle of either parity protects a cut. The named labels and hence the finite quaternion volume obstruction are unchanged. None of this reconstructs a global BSD arithmetic family or proves an actual-prime bound.

```js
function make(k,m){
 const d=2,A=[0,1],H=[k,k+1], Q=[];
 for(const a of A)for(let i=k;i<k+m;i++)for(let j=i+1;j<k+m;j++)Q.push([a,i,j]);
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)for(const h of H)Q.push([i,j,h]);
 if(k===2)return Q;
 const route=[];
 for(let r=2;r<k;r++){
  const L=Array.from({length:m-2},(_,j)=>k+2+j);
  for(const j of r%2?L.reverse():L)route.push([r,j]);
 }
 const [u,v]=route[0];Q.push([u,k,v]);
 for(let i=1;i<route.length;i++){
  const [r,j]=route[i-1],[s,h]=route[i];
  if(r===s)Q.push([r,Math.min(j,h),Math.max(j,h)]);
  else if(j===h)Q.push([r,s,j]);
  else throw Error("snake");
 }
 const [r,j]=route.at(-1);Q.push([r,k+1,j]);
 return Q;
}
for(const [k,m] of [[2,2],[2,3],[3,3],[3,4],[3,5],[4,4]]){
 const n=k+m,T=make(k,m), N=(k-2)*(m-2);
 if(new Set(T.map(t=>t.join())).size!==T.length||
    T.length!==k*(k-1)+m*(m-1)+(N?N+1:0))throw Error("size");
 let e=0,F={};
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)F[i+","+j]=1<<(e++);
 const g=(i,j)=>F[i+","+j]||0, codes=T.map(([i,j,k])=>g(i,j)^g(j,k)^g(i,k));
 const parity=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1};
 for(let u=1;u<(1<<e);u++){
  let dist=0;
  for(const c of codes){dist+=parity(c&u);if(dist>=2)break;}
  if(dist<2)throw Error("distance");
 }
}
```
