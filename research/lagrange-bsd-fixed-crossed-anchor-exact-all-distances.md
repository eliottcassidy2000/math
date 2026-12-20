# Exact fixed crossed-anchor repairs for every distance

Keep the entire original crossed-anchor triangle bank at distance d, with 2≤d≤k≤m. Put r=k−d, s=m−d, N=rs and Δ=r+s−2. The exact number of **extra** distinct reads is

    0                              if N=0,
    ceil(d(N+1)/2)                 if N>0 and d≤Δ,
    dN−NΔ/2                        if N>0 and d>Δ.

This is the retained-bank problem; the [unrestricted optimum](https://github.com/eliottcassidy2000/math/blob/783a0ba537512155ed4c416cd47ac645edf7f68e/research/gauss-bsd-exact-mixed-bank-all-rectangles-all-distances.md) may redesign the base and is lower.

The [grounded reduction](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md) is exact even when raw base observations can be damaged: a difference invisible on fewer than d base reads has only hidden cross signs. Thus the repair is precisely a d-edge-connected graph on the rook board plus ground, with simple rook edges and at least d distinct available ground incidences per cell. Degree gives the first nonzero lower bound. Hidden-degree counting gives the sparse lower bound, attained by all rook edges plus d−Δ ground incidences at each hidden cell, as [proved earlier](https://github.com/eliottcassidy2000/math/blob/5bed05cfa2127fecee34b3f5acf4097fb6a89189/research/lagrange-bsd-grounded-rook-repair-prisms-and-products.md). Below assume d≤Δ.

## Known boundary cases and ordinary products

Distance [two](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md) and [three](https://github.com/eliottcassidy2000/math/blob/67ec3a6d55fc7b117b6c77971ef1c93aa88062c3/research/weil-bsd-fixed-crossed-anchor-exact-distance-three.md) are already solved. A single hidden row allows a Harary graph directly on the hidden cells and ground. [The two-hidden-row result](https://github.com/eliottcassidy2000/math/blob/319f5ac4349d9fbba18f771b4a61141a4a3ac766/research/heraclitus-bsd-fixed-crossed-anchor-sharp-grounded-product.md#removing-one-matching-cures-the-odd-side-parity-defect) covers both parities. Assume 3≤r≤s henceforth.

For even d, split d into two even degrees at least 2 and within the factor capacities r−1 and s−1. This always works except when both r,s are even and d=Δ: then take the two odd degrees r−1,s−1. To see the allocation, sum the largest even degrees on both factors. It is Δ, Δ−1, or Δ−2 according as zero, one, or two dimensions are even, and all even sums between 4 and that sum occur. For odd d with at least one even dimension, assign odd degree (at least 3) to an even dimension and even degree (at least 2) to the other. The attainable odd sums run from 5 up through the greatest odd value at most Δ.

Take regular edge-connected Harary factors at those degrees and form their rook Cartesian product. The [regular-product cut argument and grounding](https://github.com/eliottcassidy2000/math/blob/5bed05cfa2127fecee34b3f5acf4097fb6a89189/research/lagrange-bsd-grounded-rook-repair-prisms-and-products.md) attain the degree bound. The inequalities in that argument hold automatically: if a,b are the selected degrees, rb≥a+b and sa≥a+b because a≤r−1, b≤s−1.

## The remaining odd-by-odd boards at odd distance d≥5

Here Δ is even. There are three constructions. In each we end with all N+1 degrees exactly d. Routing an old edge xy through ground means replacing it with x–ground–y; this cannot decrease any cut separating old vertices.

**1. Both dimensions at least 5, d≤Δ−3.** Split d−1 into even a,b≥2 with a≤r−3, b≤s−3. Start with the rook product of the corresponding powers of the two cycles. Its cuts of size d−1 are only singletons: if all rows or columns split, the lower bound rb or sa is strictly greater than a+b because both degrees are at least two. In the remaining case a cut of size a+b could split only one row and one column. All unsplit rows and columns agree at their intersections, so the cut isolates their one common exceptional cell.

The unused edges in each factor contain a Hamilton cycle: step (t−1)/2 on an odd factor of size t, which is coprime to t. Use a near-perfect matching inside every row leaving the same column, then another near-perfect matching within that column. One cell u remains unmatched. Attach u to ground and reroute (d−1)/2 old product edges through ground, including one edge not incident to u. A non-singleton old cut already costs at least d; an old singleton other than u gains a matching edge. For u, either its direct ground edge crosses or the nonincident rerouted edge provides two crossings. The ground-only cut has degree d.

**2. Three rows, d≤Δ−3.** Start with K₃ times the (d−3)-regular power of the column cycle. The product is even regular of degree d−1, so all cuts are even. As above its minimum cuts isolate a cell; any other cut costs at least d+1. Delete the vertical edge between the first two rows at column 0. In each of those rows, on the unused Hamilton cycle with step (s−1)/2, put the two edges incident to column 0 and match all other remaining cells along the resulting path. (The two neighbors of 0 are already covered.) In row three use the near-perfect matching leaving column 0 uncovered. The two deletion endpoints each gain two new incidences; all other cells gain one except u in row three. Attach u to ground and reroute as in case 1, including one edge avoiding u. Removing the original vertical edge loses at most one crossing on a nonsingleton cut, and all singleton cuts are protected by the degrees and that reroute. The ground has degree d.

**3. The top odd distance d=Δ−1.** Here s≥5, since d≥5. Start with the full rook graph. In each row remove a matching of all columns except column 0; in column 0 remove a matching of all rows except row 0. Every cell now has degree d except u=(0,0), which has d+1. A split row pays at least s−2, a split ordinary column r−1, and a split special column at least r−2. These facts follow from the edge connectivity of a complete graph minus a matching.

All cuts of size at most d isolate a cell. If all rows are monochromatic, the vertical payment alone exceeds d; if all columns are monochromatic, the horizontal payment r(s−2) exceeds d because s≥5. With a split row and a split ordinary column, a cut of size at most d can split only one of each and no special column, hence isolates a cell. Finally, if only the special column splits, the ordinary columns must all have one color, as otherwise every row splits. Each special cell of the other color contributes s−1 horizontal crossings, so there can be only one such cell. These cases prove the assertion.

Delete an edge u–v and attach v to ground. This reduces u's degree by one and preserves v's. Reroute (d−1)/2 other edges through ground, including one not incident to v. A nonsingleton old cut can lose at most one edge from its old cost at least d+1. An old cut isolating v either gets the direct ground crossing back or is protected by the nonincident reroute. At u the old degree was d+1, and every other singleton loses nothing. The ground again has degree d.

All three constructions attain d(N+1)/2, the remaining integral lower bound. No internal rook query is repeated; parallel ground edges have distinct anchor measurements. These are finite-observation designs, not global height comparisons.

## Exact replay of the three new odd-board cases

```js
const checked=(()=>{
const complete=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const power=(n,d)=>complete(n).filter(([i,j])=>Math.min(j-i,n-j+i)<=d/2);
function prod(r,s,G,H){
 const E=[];for(const [i,j] of G)for(let a=0;a<s;a++)E.push([i*s+a,j*s+a]);
 for(const [i,j] of H)for(let a=0;a<r;a++)E.push([a*s+i,a*s+j]);return E;
}
function mincut(N,E){
 const A=Array.from({length:N},()=>new Int16Array(N));for(const [u,v] of E){A[u][v]++;A[v][u]++;}
 let V=Array.from({length:N},(_,i)=>i),ans=Infinity;
 while(V.length>1){let z=new Int16Array(N),seen=new Uint8Array(N),prev=-1;
  for(let j=0;j<V.length;j++){
   let v=-1;for(const u of V)if(!seen[u]&&(v<0||z[u]>z[v]))v=u;
   if(j===V.length-1){ans=Math.min(ans,z[v]);for(const u of V)if(u!==prev&&u!==v){A[u][prev]+=A[u][v];A[prev][u]+=A[v][u];}V=V.filter(u=>u!==v);}
   else{seen[v]=1;for(const u of V)z[u]+=A[v][u];prev=v;}
  }
 }return ans;
}
function oddRepair(r,s,d){
 const N=r*s, delta=r+s-2, E=[];
 function finish(u,v) {
   const z=E.findIndex(([a,b])=>a<N&&b<N&&a!==v&&b!==v);
   if(z<0)throw Error("missing reroute");
   E.unshift(...E.splice(z,1));
   const T=E.splice(0,(d-1)/2);
   for(const [a,b] of T){if(a===N||b===N)throw Error("not a rook edge");E.push([a,N],[b,N]);}
   return E;
 }
 if(d===delta-1){
   const H=complete(s).filter(([i,j])=>!(i%2===1&&j===i+1));
   const V=complete(r).filter(([i,j])=>!(i%2===1&&j===i+1));
   E.push(...prod(r,s,[],H));
   for(let j=0;j<s;j++)for(const [a,b] of j===0?V:complete(r))E.push([a*s+j,b*s+j]);
   const ix=E.findIndex(([a,b])=>a===0&&b===1);E.splice(ix,1);
   E.push([1,N]);return finish(0,1);
 }
 if(r===3){
   E.push(...prod(3,s,complete(3),power(s,d-3)));
   E.splice(E.findIndex(([a,b])=>a===0&&b===s),1);
   const C=Array.from({length:s},(_,i)=>i*((s-1)/2)%s);
   for(let a=0;a<3;a++){
     if(a<2){E.push([a*s,a*s+C[1]],[a*s,a*s+C[s-1]]);
      for(let i=2;i<s-1;i+=2)E.push([a*s+C[i],a*s+C[i+1]]);
     }else for(let i=1;i<s;i+=2)E.push([a*s+C[i],a*s+C[i+1]]);
   }
   E.push([2*s,N]);return finish(2*s,2*s);
 }
 let a=2;while(d-1-a>s-3)a+=2;
 const b=d-1-a;
 if(a>r-3||b<2)throw Error("split");
 E.push(...prod(r,s,power(r,a),power(s,b)));
 const C=Array.from({length:s},(_,i)=>i*((s-1)/2)%s);
 const V=Array.from({length:r},(_,i)=>i*((r-1)/2)%r);
 for(let i=0;i<r;i++)for(let j=1;j<s;j+=2)E.push([i*s+C[j],i*s+C[j+1]]);
 for(let i=1;i<r;i+=2)E.push([V[i]*s,V[i+1]*s]);
 E.push([0,N]);return finish(0,0);
}
let tests=0;
for(let r=3;r<=9;r+=2)for(let s=r;s<=13;s+=2)for(let d=5;d<=r+s-2;d+=2){
 const N=r*s,E=oddRepair(r,s,d);
 if(E.length!==d*(N+1)/2||mincut(N+1,E)!==d)throw Error([r,s,d]);
 const seen=new Set();
 for(const [u,v] of E)if(u<N&&v<N){
   const key=Math.min(u,v)+","+Math.max(u,v);
   if(seen.has(key)||((u/s|0)!==(v/s|0)&&u%s!==v%s))throw Error("illegal");
   seen.add(key);
 }
 tests++;
}
return tests;
})();
if(checked!==78)throw Error("replay count");
```
