# Exact Lucas pulse price via a banded Newton transfer

The [aligned slotwise XOR metric](https://github.com/eliottcassidy2000/abstract-structures/blob/1319b87381e509ed6048f832e6f5c2d87667db3c/cards/marked-ray-escape/gilbreath-phase-word-pulse-metric.md) computes exact prices by breadth-first search on all 2^W phase words, where W=P−r and r is the collar radius. For fixed small r, the same exact price takes **linear time in W after the low Pascal transform**, with a constant exponential only in r. The transfer memory never exceeds 2^r states, even when P is large. No random-sign or independent-route assumption is used.

Write b_j(h)=binom(h,j) mod 2. A pulse gate is b_j(h+t), 0≤t≤r. In Newton coordinates Vandermonde gives
```
b_j(h+t) = sum_(k subset of t) b_(j−k)(h),
```
discarding indices outside 0,…,W−1. These b_j form a unitriangular basis; in characteristic two the evaluation-to-coefficient matrix is the same binary Pascal transform. Hence each pulse occupies a subset of a contiguous coefficient interval of length ≤r+1. The change of basis is essential: the original truth table of the gate can occupy many widely separated phase sites.

Group the possible pulses by the first coefficient at which they are nonzero. For each position cache the cheapest XOR subset of its group, via a tiny breadth-first search on r+1 bits (or short 0/1 knapsack; a shortest solution never repeats an atom). Sweep the coefficients left to right. At step i the incoming r-bit state is the accumulated contribution on coefficients i through i+r−1 from earlier groups. XOR a word from group i, require the current bit to match, drop it, and propagate the remaining r bits at the exact added price. Start and finish at zero. This is exhaustive because every pulse is assigned to exactly its first occupied position and no future group can change an already fixed bit. The dynamic program costs O(W 4^r), with one O(W log W) binary Pascal transform (or that transform applied to packed high slots in parallel). It prices the existing relaxation exactly; it does not require the sharp per-slot solutions to assemble into a legal fold path.

For r=0 the price is the number of nonzero Newton coefficients. For r=1 the bank in Newton coordinates consists exactly of singles and neighboring pairs. A run of j ones therefore costs ceil(j/2): matching adjacent ones achieves this. For a lower bound, decompose an edge subset used in an XOR solution into paths. A path of length at least two can be replaced at no greater cost by two singletons at its endpoints. The remaining adjacent pairs can only save over singletons when both endpoints are ones and are disjoint. Thus adding a long sea of zero phase coefficients does not force an exponentially large state space. For two or more aligned time blocks, one can combine this low-radius transfer with [Hadamard's same-gate penalty](https://github.com/eliottcassidy2000/math/commit/c5fec7e7a2d1b5223a3973a9f9449b8fe2f4eb20): if allowing any nonempty block incidence vector per pulse as a relaxation, use one r-bit state per block and charge one for each common atom with its chosen block incidence.

## Exact cross-check

This standalone replay compares the new transfer to Euler's direct BFS for **129,558** phase words (P=4,8,16 and radii through five). Bounds for a fixed last-black radius remain distinct from growing collars and do not imply a proof of Gilbreath.

```js
function engine(P,r){
 const W=P-r,B=1<<r,S=B<<1;
 const g=Array.from({length:W},()=>new Set());
 for(let t=0;t<=r;t++)for(let j=0;j<P;j++){
   const v=[];for(let k=0;k<=t;k++)if((k&t)===k&&j-k>=0&&j-k<W)v.push(j-k);
   if(v.length){const a=v[v.length-1];g[a].add(v.reduce((b,i)=>b|(1<<(i-a)),0));}
 }
 const ts=g.map(G=>{
   const d=new Int16Array(S).fill(-1),q=[0];d[0]=0;
   for(let k=0;k<q.length;k++)for(const a of G){const u=q[k]^a;if(d[u]<0){d[u]=d[q[k]]+1;q.push(u)}}
   return [0,1].map(b=>q.filter(a=>(a&1)===b).map(a=>[a,d[a]]));
 });
 const a=new Int32Array(B),b=new Int32Array(B);
 function cost(y){
  a.fill(1e6);a[0]=0;
  for(let i=0;i<W;i++){
   b.fill(1e6);const bit=y(i);
   for(let m=0;m<B;m++)if(a[m]<1e6)
    for(const [g,c] of ts[i][bit^(m&1)]){
     const t=(m^g)>>1,v=a[m]+c;if(v<b[t])b[t]=v;
    }
   a.set(b);
  }
  return a[0];
 }
 return {cost, W};
}
function plain(P,r){
 const W=P-r,d=new Int16Array(1<<W).fill(-1),q=[0],bank=new Set();d[0]=0;
 for(let t=0;t<=r;t++)for(let j=0;j<P;j++){
   let g=0;for(let i=0;i<W;i++)if((j&(i+t))===j)g|=1<<i;
   if(g)bank.add(g);
 }
 for(let i=0;i<q.length;i++)for(const a of bank){const x=q[i]^a;if(d[x]<0){d[x]=d[q[i]]+1;q.push(x)}}
 return d;
}
let checks=0;
for(let P of [4,8,16])for(let r=0;r<P;r++){
 if(r>5)break; const {cost,W}=engine(P,r),d=plain(P,r);
 for(let y=0;y<d.length;y++){
  let x=y;for(let k=1;k<W;k*=2){for(let i=0;i<W;i++)if(i&k)if(x>>(i^k)&1)x^=1<<i;}
  if(cost(i=>(x>>i)&1)!==d[y])throw Error([P,r,y,d[y]]);
  checks++;
 }
}
console.log(checks);
```
