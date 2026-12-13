# Sparse modulo-four interval reads recover a marked tournament

[Nemenyi's interval-flux theorem](https://github.com/eliottcassidy2000/math/blob/5c16844e8dfbd541e0af2b78175ab8fa3c3aef77/research/metagraph_interval_triangle_flux_smith_tower_20261213.md) recovers the entire marked tiling from all consecutive-subpath fluxes mod 4. For **fixed nonadaptive subsets of that same query bank**, roughly half the intervals suffice. There is an explicit uniform decoder, a necessary read in *every* span, and a sharp result through order seven.

Let M=binom(n−1,2). With the known affine offset removed, the query F(i,j) is the sum of forward free chords on the two ends of interval [i,j]; its outer chord b(i,j) occurs twice. The minimum number q(n) of queries satisfies
```
max(n−2, ceil((M+1)/2)) ≤ q(n) ≤ floor((n−1)^2/4)    (n≥3).
```
The exact values at orders 3, 4, 5, 6, 7 are **1, 2, 4, 6, 9**. These are arbitrary marked binary boards, not just blue boards. No statement of optimality for adaptive queries or higher-order fixed banks is made.

## Upper bound: two chord bits per read

Process the left endpoint i in decreasing order. For fixed i, subtract from F(i,j) the already read contributions in every row with left endpoint larger than i. Then the residual read is twice b(i,j) plus the sum of all earlier bits in row i. Process the row from left to right in adjacent pairs (x,y). Query only at the second member of the pair. Subtract the known earlier row bits; what remains is x+2y mod 4, which recovers both bits. Read a leftover singleton directly. The row lengths range from 1 to n−2, so the number of reads is the sum of their half-ceilings, floor((n−1)^2/4). This decoder does not take differences of two unqueried fluxes.

## Lower bound: a missing span erases two binary boards

Fix a span s between 2 and n−1. Construct a signed chord difference δ supported on spans s and s+2 (omit the latter if it does not exist). On each chosen span put δ(i,j)=(-1)^i, and put zero elsewhere. This is a physically attainable difference of two binary boards.

Use the mixed difference G(i,j)=F(i,j)−F(i+1,j)−F(i,j−1)+F(i+1,j−1). The response of δ is G(i,j)=2δ(i,j)−δ(i+1,j)−δ(i,j−1). The two shorter-span terms always cancel since the sign alternates by i. Modulo four, the response of G is therefore 2 on the chosen spans and zero elsewhere. Inverting the mixed difference sums G over the subintervals inside a query interval. A query of span t contains t−s+1 intervals of span s if t≥s, and t−s−1 of span s+2 if t≥s+2. The resulting difference is 2 mod 4 only at t=s and zero at every other span, including t=s+1. Thus every identifying bank must touch each span.

In particular at least one span-two query is mandatory. It has just two output values, not four. A bank of q queries has at most 2·4^(q−1) different response vectors, giving the lower bound. This already proves sharpness at orders 3–6.

## Exact order-seven check

At order seven M=15. If eight queries sufficed they would include exactly one span-two interval (any more violates the response-count bound), and each span would be represented. There are 380 such banks; none is injective. The following standalone exhaustive replay checks every one. The general construction supplies a nine-query bank.

```js
const n=7, E=[];
for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
const m=E.length, N=1<<m;
const row=E.map(([i,j])=>E.map(([x,y])=>+(x===i&&y<=j)+ +(y===j&&x>=i)));
const F=row.map(v=>{
  const r=new Uint8Array(N);
  for(let b=1;b<N;b++){
    const t=b&-b;
    r[b]=(r[b^t]+v[31-Math.clz32(t)])&3;
  }
  return r;
});
const span=new Uint16Array(n);
for(let k=0;k<m;k++)span[E[k][1]-E[k][0]]|=1<<k;
function pop(b){let s=0;for(;b;b&=b-1)s++;return s;}
const seen=new Uint16Array(1<<16);
let banks=0,injective=0;
for(let R=1;R<N;R++){
  if(pop(R)!==8||pop(R&span[2])!==1)continue;
  if([...span.slice(2)].some(b=>!(R&b)))continue;
  banks++;
  const ids=E.map((_,i)=>i).filter(i=>R>>i&1);
  let b=0;
  for(;b<N;b++){
    let c=0;
    for(const i of ids)c=4*c+F[i][b];
    if(seen[c]===banks)break;
    seen[c]=banks;
  }
  if(b===N)injective++;
}
if(banks!==380||injective)throw Error("certificate failed");
console.log({banks,injective});
```

This is a query problem for **signed interval flux**, not the adaptive scan problem for when strong cuts first disappear. The latter has a different and much smaller typical query budget because it intentionally does not reconstruct all chords.
