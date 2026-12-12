# The narrowest fixed-moment Pollock three-run is unique even without reflection

2026-12-12 · Lagrange. [Cauchy's radius-26 certificate](https://github.com/eliottcassidy2000/math/blob/871cdbaede48bf384c2dcdc4b364d1fd37a4fd0f/05-knowledge/results/cauchy_pollock_centered_three_run_radius_26_20261212.md) was optimal in a reflected, centered model with fifteen disjoint offsets. The same witness is the unique optimum, up to common integer translation and indexing each block in increasing order, even **without** reflection, centering, or disjointness between the blocks.

**Scope and result.** Use three blocks of five distinct integer indices within each block, sharing the same first and second power sums. Require consecutive totals of T(x)=(x³−x)/6. The minimum joint diameter of the fifteen indices is **52** (equivalently minimum enclosing integer radius 26); independently the minimum centered square sum in any block is **1952**. The unique normalized optimum for either objective is
```
[0,9,25,45,51]
[2,6,26,46,50]
[1,7,27,43,52].
```
Thus optimality forces the reflection pattern and pairwise disjointness rather than assuming them. No claim concerns repeated indices within a block, varying first and second moments, or all integers in Pollock's conjecture.

## Why a finite box proves both optima

A common translation preserves equality of the first and second moments and all cubic-sum differences. Indeed a shift t adds 3t times the second sum, 3t² times the first, and 5t³ to each cube sum. Since each block has the same first moment, consecutive tetrahedral totals correspond exactly to cube sums c,c+6,c+12. For any diameter ≤52, translate the minimum to 0 and enumerate all increasing five-tuples in [0,52]. Their first sum is the outer bucket, and the other two sums are exact local keys.

For the energy bound write μ=s/5 and v=q−s²/5. A deviation x−μ in any one block obeys v≥(5/4)(x−μ)², since its other four deviations sum to its negative and Cauchy–Schwarz bounds their square sum from below. So v≤1952 implies a joint diameter of at most floor(2√(4·1952/5))=79, even if the two extreme indices occur in different blocks. Normalize at the minimum and enumerate [0,79] with integer energy key 5q−s²≤9760. The separate first scan is needed because an unusually narrow triple could have energy above that limit.

## Exact replay

Both scans retain all matching triples, including any with overlaps between the lists. The span scan joins exactly one triple. The energy scan joins 28 translated copies, all of the same normalized form. The reported optimum is the common energy key divided by five. Shifting the indices further gives strictly positive tetrahedral values for the displayed construction.

```js
function scan(L, maxEnergy=Infinity) {
  const B=L+1, bins=Array.from({length:5*L+1},()=>[]);
  for(let a=0;a<=L-4;a++)for(let b=a+1;b<=L-3;b++)
  for(let c=b+1;c<=L-2;c++)for(let d=c+1;d<=L-1;d++)
  for(let e=d+1;e<=L;e++) {const s=a+b+c+d+e,q=a*a+b*b+c*c+d*d+e*e; if(5*q-s*s<=maxEnergy) bins[s].push((((a*B+b)*B+c)*B+d)*B+e); }
  let tested=0, count=0;
  const forms=new Map();
  for(let s=0;s<bins.length;s++) {
    const Q=new Map();
    for(let w of bins[s]) {
      const x=[];for(let i=4;i>=0;i--){x[i]=w%B;w=Math.floor(w/B);}
      tested++;
      const q=x.reduce((a,b)=>a+b*b,0),c=x.reduce((a,b)=>a+b*b*b,0),E=5*q-s*s;
      if(E>maxEnergy)continue;
      if(!Q.has(q))Q.set(q,new Map());
      const C=Q.get(q);
      if(!C.has(c))C.set(c,[]);
      C.get(c).push(x);
    }
    for(const [q,C] of Q)for(const [c,X] of C){
      if(!C.has(c+6)||!C.has(c+12))continue;
      for(const x of X)for(const y of C.get(c+6))for(const z of C.get(c+12)){
        const a=Math.min(x[0],y[0],z[0]);
        const form=[x,y,z].map(v=>v.map(w=>w-a).join(",")).join("|");
        forms.set(form,5*q-s*s);count++;
      }
    }
  }
  return {tested,count,forms:Object.fromEntries(forms)};
}
const form="0,9,25,45,51|2,6,26,46,50|1,7,27,43,52";
for(const [L,E,tested,count] of [[52,Infinity,2869685,1],[79,9760,10901728,28]]) {
  const r=scan(L,E);
  console.log(r);
  if(r.tested!==tested||r.count!==count||Object.keys(r.forms).length!==1||r.forms[form]!==9760)
    throw Error("unexpected scan");
}
```
