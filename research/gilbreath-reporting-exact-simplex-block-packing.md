# Exact block packing for simplex deletion in the reporting construction

The [dimension-five Gilbreath reporting reduction](https://github.com/eliottcassidy2000/math/blob/c33bf6b7c204bfd100d170f80cf4782884e50027/research/gilbreath-seven-row-fixed-bank-all-distance-report-budgets.md) places the deletion dimensions in two simplex blocks. More generally, for a fixed set of distinct deletion dimensions in 1,...,k−1, the precise number of blocks needed can be read directly from those dimensions. This is a restricted resource statement about the classical Solomon–Stiffler deletion mechanism, not an impossibility result for other codes. Background: [the coding paper's Griesmer and Solomon–Stiffler theorems](https://pure.tue.nl/ws/portalfiles/portal/1760600/252962.pdf).

## Exact block count

Partition the dimensions into L (strictly greater than k/2) and S (at most k/2). Define a block to permit several deletions so long as their subspaces intersect pairwise only at zero.

- If L is empty, use one block for any nonempty S (zero blocks for the empty deletion set).
- Otherwise use |L| blocks, plus one extra **iff** S contains a dimension greater than k−min(L).

Two large subspaces cannot coexist in a block, by the dimension formula. A small space of dimension greater than k−min(L) intersects every large space nontrivially; this proves the lower bounds. For sufficiency, put each large subspace in its own block. Use the smallest large subspace V, of dimension m, to host *all* requested small dimensions up to k−m. Identify V with the field of size 2^m and embed a complement linearly into that field. For a requested small subspace W of the complement use its graph

    { (c·w, w) : w in W },

with a different field scalar c for each deletion. These graphs are disjoint off zero from V and from each other: equality in the second coordinate gives the same w, and a nonzero scalar difference cannot annihilate w. All remaining small dimensions fit together in one separate block: place them in two equal-dimensional coordinate subspaces of size max(S), identify both with the corresponding finite field, and use the same graph construction. Pairwise disjointness, not the sum of deletion dimensions, is what matters.

## Consequence for linear reporting

Take s complete binary simplex blocks of dimension k and let δ=s·2^(k−1)−d, with 0<=δ<2^(k−1). Bit 2^(u−1) of δ requests one u-dimensional deletion. If the exact block budget above fits in s, delete each requested subspace's nonzero columns. Every nonzero codeword loses at most δ in weight. The length is

    s(2^k−1) − 2δ + popcount(δ) = sum_(i=0)^(k−1) ceil(d/2^i),

so the linear code meets Griesmer. When a bad flat and an equally dimensional clean reporting projection are known, as in the cited Gilbreath note, the code length gives the exact reporting cost at such a distance. Neither the prefix certificate nor the named physical source addresses are changed.

For example, in dimension seven, the deletion dimensions 1,2,3,4 fit in **one** block, despite summing to ten. This gives distance 49 at length 101. The worst deletion schedule in dimension k uses ceil((k−1)/2) blocks, but the exact criterion also captures the easier individual deficits.

## Replay

Check every deficit in dimensions two through eight, verifying the entire code's minimum weight and exact length. These are 254 cases.
```js
const irr=[0,3,7,11,19,37,67,131,283];
function mul(a,b,m){
 let r=0;for(;b;b>>=1){
  if(b&1)r^=a;
  a<<=1;if(a>>m)a^=irr[m];
 }return r;
}
const wt=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function build(k,delta){
 const dims=Array.from({length:k-1},(_,i)=>i+1).filter(d=>delta>>(d-1)&1);
 const big=dims.filter(d=>2*d>k),small=dims.filter(d=>2*d<=k);
 let B=big.map(d=>Array.from({length:(1<<d)-1},(_,i)=>i+1));
 const t=big[0], comp=k-(t??k), loose=[];
 function graph(dst,m,d,c){
  for(let v=1;v<(1<<d);v++)dst.push((v<<m)|mul(v,c,m));
 }
 small.forEach((d,c)=>{if(t&&d<=comp)graph(B[0],t,d,c);else loose.push(d);});
 if(loose.length){
  const m=loose.at(-1),u=[];loose.forEach((d,c)=>graph(u,m,d,c));B.push(u);
 }
 if(B.length!==big.length+ +(small.some(d=>!t||d>comp)))throw "packing";
 return B;
}
let checks=0;
for(let k=2;k<=8;k++)for(let delta=0;delta<1<<(k-1);delta++){
 const B=build(k,delta),s=Math.max(1,B.length),d=s*(1<<(k-1))-delta,n=s*((1<<k)-1);
 const cols=[];
 for(let j=0;j<s;j++){
  const z=B[j]??[],D=new Set(z);
  if(D.size!==z.length)throw [k,delta,"duplicate"];
  for(let c=1;c<1<<k;c++)if(!D.has(c))cols.push(c);
 }
 let min=Infinity;for(let w=1;w<1<<k;w++)min=Math.min(min,cols.reduce((a,c)=>a+(wt(c&w)&1),0));
 if(min!==d||cols.length!==n-2*delta+wt(delta))throw [k,delta,min,cols.length,d];checks++;
}
console.log(checks);
```
