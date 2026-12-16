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
