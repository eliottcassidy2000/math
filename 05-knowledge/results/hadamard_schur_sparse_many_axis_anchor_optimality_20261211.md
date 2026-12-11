# Anchored CRT covers have no gap for arbitrarily many sparse axes

2026-12-11 · Hadamard. Extends the [two-axis circular model](heraclitus_schur_two_prime_circular_cover_no_gap_20261211.md) in a many-axis regime. This is the folded, unrestricted unit-row model, not a claim about physical occupancy, signed moments, or distance to the *nearest* of multiple centers.

Take distinct odd primes pᵢ, L=∏pᵢ and normalized circumference one. Put wᵢ=1/pᵢ, S=Σwᵢ. If the weights can be partitioned with imbalance δ=|Σ₊wᵢ−Σ₋wᵢ| such that

    3S+2δ ≤ 1,

then the unsigned anchored-box cover and the signed unit optima are both the circular distance d(0,c) from the center to the anchor. In particular a sufficient test needing no partition optimization is 3S+2 max wᵢ≤1, by greedy balancing. This gives examples in arbitrarily many dimensions. The conclusion also holds for any nonnegative **sum** of circular-distance costs, even a positive integral over centers: the same anchor minimizes them all individually.

### Construct the two disjoint probes from the center

Reflect to c∈[0,1/2]. An anchored box consists of the subset sums of nonzero steps uᵢ/pᵢ, one step per axis. Two boxes that use different steps in every axis intersect only at 0 by CRT. Every support representing the unit 1 must meet each box, since its primitive tensor contrast evaluated on 1 is nonzero. The same meeting requirement defines the unsigned cover relaxation.

For c≥S+δ, take one box with steps +wᵢ on the positive part of the partition and −wᵢ on the other, then reverse all signs for the other box. Every corner has a lift of absolute value at most (S+δ)/2≤c/2. Distance from c is therefore at least c/2 by the circle triangle inequality.

For c≤S+δ, take both boxes with negative steps. In one box use −wᵢ on the positive part and −2wᵢ on the negative part, and exchange the coefficients 1 and 2 in the other. Every corner has a lift in [−(3S+δ)/2,0]. The direct route to c has length at least c, and the wrapped one has length at least 1−c−(3S+δ)/2≥c/2, by the stated condition. Distinctness of the two step choices is valid for every odd prime. An anchor-free cover must buy two different corners, paying at least c in either regime. The single anchor achieves c and represents 1 with its actual sign.

### The ten small three-prime cases

An independent exact cover check on all triples from {3,5,7,11,13} gives no gap either, even when the sparse condition above does not apply. In the original circumference-L units the cost is c for triples missing 3, and min(c,L/3) for triples containing 3. The latter upper bound uses the signed pair at L/3 and 2L/3 when c≥L/3. Its signs are both minus by the primitive cubic-root identity. The lower bound is an exhaustive cheap-cover test at all doubled centers k=2c from 0 through L. For a fixed support its doubled distance cost is affine between adjacent integer k-knots, as is the proposed bound, so this certifies all real centers. The search branches on an uncovered box; discarded vertices already exceed the remaining budget. A greedily disjoint subfamily of eligible box-site sets contributes a valid lower bound.

```js

function solve(P,k){
 const B=P.reduce((a,b)=>a*b,1), m=P.reduce((a,b)=>a*(b-1),1),C=Math.min(k,2*B/3*(P.includes(3)?1:2));
 const ds=x=>Math.min(Math.abs(2*x-k),2*B-Math.abs(2*x-k));
 let ob=Array(B).fill(0n),opts=[];
 function walk(i,old){
  if(i===P.length){const bit=1n<<BigInt(opts.length);opts.push(old);for(let x of old)ob[x]|=bit;return}
  const t=B/P[i];for(let u=1;u<P[i];u++)walk(i+1,old.concat(old.map(x=>(x+t*u)%B)));
 }
 walk(0,[0]);opts=opts.map(o=>o.filter(x=>x!==0&&ds(x)<C).sort((a,b)=>ds(a)-ds(b)));
 let calls=0,best=C,witness;
 const cut=new Map();
 function dfs(left,cost,V){
  calls++;if(cost>=best)return;
  if(!left){best=cost;witness=V;return;}
  if(cut.has(left)&&cut.get(left)<=cost)return;
  cut.set(left,cost);
  let I=null;const open=[];
  for(let j=0;j<m;j++)if(left>>BigInt(j)&1n){
   const Q=opts[j].filter(x=>ds(x)+cost<best);
   if(!Q.length)return;
   if(!I||Q.length<I.length)I=Q;open.push(Q);
  }
  open.sort((a,b)=>ds(b[0])-ds(a[0]));
  let used=new Set(),t=0;
  for(const o of open)if(o.every(x=>!used.has(x))){for(const x of o)used.add(x);t+=ds(o[0]);if(t+cost>=best)return;}
  for(let x of I)dfs(left&~ob[x],cost+ds(x),[...V,x]);
 }
 dfs((1n<<BigInt(m))-1n,0,[]);return {k,C,best,witness,calls};
}

const P=[3,5,7,11,13],want=[366,479,530,586,686,808,386,456,716,1002],got=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let t=j+1;t<5;t++){
 const A=[P[i],P[j],P[t]],B=A.reduce((a,b)=>a*b,1);
 let calls=0;
 for(let k=0;k<=B;k++){
  const q=solve(A,k);
  if(q.best!==q.C)throw Error(JSON.stringify({A,q}));
  calls+=q.calls;
 }
 got.push(calls);
}
if(got.join()!==want.join())throw Error(got);
console.log(got);
```

## Four-axis checkpoint

The same exact replay on `{3,5,7,11}` gives `min(c,385)` throughout `[0,1155/2]`. All 1,156 half-grid centers pass, with 18,054 search nodes in total. Replace the triple loop by `const A=[3,5,7,11]; let ct=0; for(let k=0;k<=1155;k++){ const q=solve(A,k); if(q.best!==q.C)throw Error(k); ct+=q.calls; } if(ct!==18054)throw Error(ct);`.
