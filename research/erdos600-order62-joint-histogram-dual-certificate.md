# One weighted hole histogram per shore in the order-62 screen

The [size-31 mandatory-coverage screen](https://github.com/eliottcassidy2000/math/blob/6c21a5ab40fca34cfb7a06d7d2245d65e16b44a5/research/erdos600-order62-size31-final-two-page-lp-census.md) prices many necessary incidence statistics in a single LP. Its original dual evaluates each price against the maximum over a separate hole histogram. One can instead keep the original nonnegative dual coefficients and charge their sum against **one common hole histogram on each shore**.

In the [coverage recurrence](https://github.com/eliottcassidy2000/math/blob/73e9e10e99dca8beed7c1bbf2449b044b3a0bc30/research/erdos600-order62-13-18-31-simultaneous-budget.md), an ordinary head contributes to a column once or twice, according to the column degree in its link. With h holes, its width is at most h+s if that degree is s. A chart's two monotone prices f₁,f₂ therefore charge f_s(h+s) at degree s. A width chart that pays once per touched column is simply f₁=f₂. It can be bounded by the same recurrence including the mandatory lower incidence budget.

On each shore set F₁=Σ yⱼ fⱼ,₁ and F₂=Σ yⱼ fⱼ,₂, using every nonnegative integer dual price yⱼ on that shore. The actual weighted charge has not changed, but the upper bound is now shist(F₁,F₂) instead of Σ yⱼ Bⱼ. It cannot increase: each chart charge is bounded by its separate maximum, and the old width-only maxima also drop the mandatory lower budget. Keep the old exact residual bound and the non-histogram prices. The two shores still relax to separate maximizing boards.

For instance at [a,b,c,x,U,V,E]=[14,17,31,145,6,6,8], with both degree classes receiving the same unit threshold, width ≥6 has histogram cap 282 and width ≥8 cap 174 separately. Their summed score has cap 353, not 456. These are optima of the histogram relaxation, not an assertion that this anchor survives the previous page screen or that any of the optima comes from an actual graph.

## Replay

Use the previous verifier's `hist` and `shist` definitions. For each previous dual certificate `[old, alpha, [raw, ...]]`, call `combined(record,raw,alpha)`. The original exact objective is in units of 1/100000.

```js

function combined(w,Q,alpha){
 const [a,b,c,x,U,V,E]=w,H=a*b-x;
 for (let swap of [0,1]){
  let f=Array(64).fill(0),g=Array(64).fill(0),old=0,used=0;
  let A=swap?[b,a,c,H,V,U,E]:[a,b,c,H,U,V,E];
  for (const [tag,y] of alpha) if(Array.isArray(tag)&&tag[0]===swap){
   let F,G,B;used++;
   if(Array.isArray(tag[1])){
     let L=tag[1];F=G=n=>L.filter(t=>n>=t).length;B=hist(...A,F);
   } else {
     let [_,l,mode,sn]=tag;
     F=sn?n=>1-(mode&1?Number(n<l):0):n=>mode&1?Number(n>=l):0;
     G=sn?n=>2-(mode&2?Number(n<l):0):n=>mode&2?Number(n>=l):0;
     B=shist(...A,F,G);
   }
   old+=B*y;for(let n=0;n<64;n++){f[n]+=y*F(n);g[n]+=y*G(n);}
  }
  if(used)Q-=old-shist(...A,n=>f[n],n=>g[n]);
 }
 return x+U+V+Math.floor(Q/100000);
}
const A=[14,17,31,93,6,6,8],f=n=>+(n>=6),g=n=>+(n>=8);
const w=[shist(...A,f,f),shist(...A,g,g),shist(...A,n=>f(n)+g(n),n=>f(n)+g(n))];
if(String(w)!=="282,174,353")throw Error(w);
```

This improves the dual certificate layer, not the underlying candidate census. No claim of closing either page is made by the local example.

## The x=145 slab is excluded

On page (14,17,31) at precisely x=145, the original single-axis screen retains 134 records. Exactly two still passed the old LP: (U,V,E,J)=(7,10,10,60) and (7,10,11,59), with bounds 651 and 649. The common histogram bounds them at **643 and 644**. Filtering the anchor loop to x=145 and replaying the displayed combination on records with old bounds above 648 suffices. This closes that slab, not the entire page.

## Further valid tightening: charge edge totals and overlap in the same histogram

One may absorb the global ordinary-edge price into either shore, adding s·y_edges to F_s. The old separate contribution y_edges(2x−E) is then removed. The overlap price can also be absorbed on either shore, independently. In one column put m=a−h and let d be its reference edge count. For n₁ degree-one and n₂ degree-two ordinary incidences put l=n₁+2n₂. Let r be their number of incidences on the reference edges. The graph constraints give
```
0 ≤ r ≤ d,       m−d ≤ l−r ≤ 2(m−d).
```
For nonnegative overlap price the maximizing choice inside this relaxation is r=min(d,l−(m−d)); this is feasible for l in the same old range [m−d,2m−d]. Thus add y_repeat·r to the column score when enumerating n₁,n₂, and remove y_repeat·E from the separate dual. The type's old lower bound on total overlap is still used when verifying its residual: replacing it by the actual overlap can only increase its weighted charge. Take the best of the four orientations for the two absorbed prices, optionally also keeping the old unabsorbed alternatives. This rule is proved valid; the numerical x=145 exclusion above already uses only the simpler common histogram.

## Complete (14,17,31) scan

On the full page, the common-histogram recertification alone reduces **88 to 16** relaxed records and the maximum upper bound **655 to 651**. That is independent of the optional absorption of edge or repeat prices described above; those were not used here. To replay all records, use the original page driver's single-axis filter F, obtain each old certificate from LP, and apply combined only when the old bound exceeds 648:
```js
records.length=0;anchored(14,17,31,648);
const K=records.filter(w=>{
 const [a,b,c,x,U,V,E,J]=w;
 return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);
});
let old=0,remain=0,cap=648;
for(const w of K){
 const [z,al,v]=LP(w);if(z<=648)continue;old++;
 const t=v?combined(w,v[0],al):z;
 if(t>z)throw Error("increased bound");
 if(t>648){remain++;cap=Math.max(cap,t);}
}
if(String([K.length,old,remain,cap])!=="3506,88,16,651")throw Error([K.length,old,remain,cap]);
```
These are upper-bound certificates for relaxed reference records. They do not realize 651 or settle this page.
