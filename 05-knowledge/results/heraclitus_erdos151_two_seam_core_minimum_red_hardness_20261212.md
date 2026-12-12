# With two seams per patch, finding a palette is easy but minimizing red is NP-complete
December 12, 2026. [Weil's crowded seam theorem](../../research/erdos151-thin-patch-crowded-seam-two-core.md) gives an exact-one red certificate when each thin patch meets at most two shared edges in the seam 2-core. The theorem does not extend to minimizing red: the decision version is NP-complete on literal K4-free hosts, even with **single-triangle patches, at most two shared edges per patch, and at most three triangles per shared edge**. It is NP-complete both for exact-one palettes and for all legal palettes (triangle-free red and no all-blue maximal clique). This contrasts with the polynomial forest case and with [the directed hub models](nemenyi_erdos151_hub_detours_directed_pathwidth_20261212.md), where a diagonal lower bound already gives the optimum before reconfiguration.

## The same optimum for both palette rules

Let H be an arbitrary finite simple graph without isolated vertices. Subdivide every edge twice to make a graph G consisting of length-three paths u–a–b–v with distinct interior vertices. Add one hub joined to all vertices of G, obtaining a host P. Since G is triangle-free, P is K4-free, all triangles are a base edge and its two spokes, and all maximal cliques are triangles. Use each triangle as its own patch. At every segment triangle there are just two possible seams, its two spokes, since the base edge is private. Each spoke occurs in deg_G(w) triangles, so multiplicity is at most three whenever H is subcubic. Setting all spokes blue and all base edges red gives an immediate exact-one certificate.

Let S⊆V(H) be the original vertices whose spokes are red. On one three-edge path the endpoint spokes are already fixed. A red interior spoke or a red base edge is private to that path; count these extra reds. The local minimum is 2 if neither endpoint spoke is red, and 1 otherwise, under *either* rule:

- With neither red, each of the three triangles needs a red and an interior edge can cover at most two. Red the a-spoke and the bv base edge.
- With only u red, the last triangle needs a red. Red the b-spoke. With only v red, reflect.
- With both red, the middle triangle needs a red. Red the ab base edge.

Each witness in this list has exactly one red per triangle. Thus writing n=|V(H)|, m=|E(H)| and T=V(H)∖S, both global optima equal
     
    min_S (|S|+m+|E(H[T])|)
       = n+m − max_T (|T|−|E(H[T])|)
       = n+m − α(H).

The final equality follows because repeatedly deleting one vertex incident to an induced edge produces an independent subset of T of size at least |T|−|E(H[T])|, and a maximum independent set attains α(H). This is an explicit value-preserving reduction up to the displayed additive constant and reversal of the objective. An optimum palette also decodes to a maximum independent set by the same deletion rule. There is no need to find a particular triangle selection first.

[Alimonti and Kann](https://doi.org/10.1016/S0304-3975(98)00158-3) establish hardness of maximum independent set on graphs of degree at most three. Isolated vertices can be removed and their known contribution to α subtracted from the threshold. Thus the reduction proves the multiplicity-three version. Both decision problems are in NP on the promised class because every maximal clique is a triangle here, and a red set can be verified by inspecting all triples and any maximal edges. The result concerns optimizing the certificate, not deciding existence of a certificate or disproving #151.

## Exact replay

The replay enumerates the five private color bits per path without assuming their costs, then verifies both objectives against brute force independence numbers on all 814 labeled isolate-free source graphs of orders 2–5 (25,268 original-spoke assignments). Both local tables agree: 2,1,1,1 in endpoint-bit order.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
const costs=Array.from({length:4},(_,ends)=>{
 let any=Infinity,exact=Infinity;
 for(let q=0;q<32;q++){
  const s=[ends&1,q&1,q>>1&1,ends>>1&1];let ok=true,one=true;
  for(let j=0;j<3;j++){
   const reds=s[j]+s[j+1]+(q>>(j+2)&1);
   if(reds===0||reds===3)ok=false;if(reds!==1)one=false;
  }
  if(ok)any=Math.min(any,pc(q));if(one)exact=Math.min(exact,pc(q));
 }
 return [any,exact];
});
let graphs=0,assignments=0;
for(let n=2;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let m=0;m<(1<<E.length);m++){
  const F=E.filter((_,i)=>(m>>i)&1);if(F.reduce((S,[a,b])=>S|1<<a|1<<b,0)!==(1<<n)-1)continue;
  let alpha=0,min=[Infinity,Infinity];
  for(let s=0;s<(1<<n);s++){
   if(F.every(([a,b])=> !((s>>a&1)&&(s>>b&1))))alpha=Math.max(alpha,pc(s));
   const v=[pc(s),pc(s)];for(const [a,b] of F){
    const [x,y]=costs[(s>>a&1)+2*(s>>b&1)];v[0]+=x;v[1]+=y;
   }
   min=min.map((x,j)=>Math.min(x,v[j]));assignments++;
  }
  if(min.some(x=>x!==n+F.length-alpha))throw Error(JSON.stringify({n,m,alpha,min}));
  graphs++;
 }
}
console.log({graphs,assignments,costs});
```
