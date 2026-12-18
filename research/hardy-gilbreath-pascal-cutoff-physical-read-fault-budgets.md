# Read budgets for distinguishing two Pascal cutoffs without re-reading a site

Let C_p(L,D) be the L-site Pascal code using degrees 0,…,D−1 over F_p. We are promised that the displayed word belongs to C_p(L,D). Is it in C_p(L,A), for some 0≤A<D? In the binary cap-two extreme-run model this asks whether a run already known to die by D actually dies by an earlier fold A. A point probe reads one physical site, at most once. There may be at most t wrong answers and e visible erasures across the entire protocol.

For **D a power of p** and L≥D, the exact result is:
```
possible iff floor(L/D) ≥ 2t+e+1;
adaptive minimum       D(t+1)+t+e;
fixed minimum          D(2t+e+1).
```
This is independent of A. The [older sparse named-read theorem](https://github.com/eliottcassidy2000/math/blob/main/research/euclid_gilbreath_sparse_pascal_adaptive_lies_erasures_20261214.md) gave the same decision budgets when a named row could be queried repeatedly. Here physical replication has to supply the repeats, and shortening can remove them altogether.

## Why periods give a sharp lower bound, not just an algorithm

By Lucas' identity, degrees below D only use the lowest log_p D digits. On the first D sites these evaluations are an invertible Pascal matrix, so the promise is exactly an arbitrary D-symbol template repeated and then possibly truncated. A difference supported on one template coordinate has nonzero highest Pascal coefficient at degree D−1: in the inverse Pascal row at D−1 all coefficients are units, since `binom(D−1,j)≡(−1)^j mod p`. The zero template and every unit singleton therefore lie on opposite sides of the earlier-cutoff test.

A fixed bank must read at least 2t+e+1 representatives of every coordinate. Otherwise erase up to e disagreements at a deficient coordinate and divide the remaining disagreements into two sets of at most t, producing the same transcript from the zero and singleton templates. This even rules out adaptivity if *all* physical repetitions at a coordinate are too few: preassign this common transcript on the entire display. Once enough representatives exist, the fixed bank reads that many per coordinate and takes the mode after erasures.

For the adaptive upper bound, read unused representatives of each coordinate until one symbol has appeared t+1 times. It is correct. Across all coordinates, their correct tallies total D(t+1), and every other answer is a lie or an erasure, adding at most t+e. Available representatives suffice even when the whole fault budget is spent on one coordinate.

For the adaptive lower bound, return e erasures first, then follow the zero transcript until the critical query that would give the last deficient coordinate t+1 reported zeros. The decoder cannot have stopped earlier, because a singleton at any deficient coordinate remains consistent. At the critical coordinate return t ones in succession starting at this query, and answer zero elsewhere. Both the zero template and the singleton remain possible: zero has used the t reported ones as lies, the singleton its t prior reported zeros. One more query is required. Thus this branch costs at least e+D(t+1)+t. If t=0 the zero transcript itself gives the bound. This is a lower bound for deciding the cutoff, not just for reconstructing the whole template.

## Shortened and non-dyadic cases

For arbitrary L,A,D the full observation vector permits this decision under t errors and e erasures iff the relative minimum distance d(C_p(L,D),C_p(L,A)) is at least 2t+e+1. Necessity takes zero versus a minimum-weight word outside the smaller code; sufficiency compares the distance between any two opposite-class candidates. The [relative Pascal footprint theorem](https://github.com/eliottcassidy2000/math/blob/77c7c0b54966b61e0e611099b3c1a4364b661faa/research/gilbreath-pascal-relative-and-dual-support-hierarchies.md) makes that distance explicit, but it does not imply the dyadic optimum read count for non-power lengths D.

For the [seven-cell run in the million-gap replay](https://github.com/eliottcassidy2000/math/blob/4fe69430fc5aee8bdca41ed50821451c19f2feb2/research/hardy-gilbreath-cap-two-extreme-run-minimum-weight.md) under a D=4 promise, the physical repetitions are 2,2,2,1. Even one adversarial erased site can hide an earlier-vs-later distinction no matter how many of the other positions are read. An eight-cell run has two copies of each position, making one erasure correctable with five adaptive versus eight fixed probes. The run model supplies no evidence that arbitrary prime prefixes have the promised cap or cutoff.

```js
function game(D,L,A,t,e){
 const K=1<<D;const label=Array.from({length:K},(_,x)=>{
  const a=Array.from({length:D},(_,j)=>x>>j&1);
  for(let i=1;i<D;i*=2)for(let j=0;j<D;j++)if(j&i)a[j]^=a[j^i];
  return a.slice(A).some(Boolean);
 });
 const M=new Map, count=Array.from({length:D},(_,i)=>Math.floor((L+D-1-i)/D));
 function rec(c,E,u){
  let tag=-1;for(let i=0;i<K;i++)if(u[i]<=t)tag=tag<0?+label[i]:tag!==+label[i]?2:tag;
  if(tag!==2)return 0;
  const key=c.join()+"/"+E+"/"+u.join();if(M.has(key))return M.get(key);
  let best=Infinity;
  for(let j=0;j<D;j++)if(c[j]){
   const d=c.slice();d[j]--;let worst=0;
   for(let b=0;b<2;b++)worst=Math.max(worst,rec(d,E,u.map((s,i)=>Math.min(t+1,s+((i>>j&1)!==b)))));
   if(E)worst=Math.max(worst,rec(d,E-1,u));
   best=Math.min(best,1+worst);
  }
  M.set(key,best);return best;
 }return rec(count,e,Array(K).fill(0));
}
for(const [D,L,t,e,w] of [[2,4,0,1,3],[2,6,1,0,5],[2,8,1,1,6],[2,7,1,1,Infinity],[4,7,0,1,Infinity],[4,8,0,1,5]])
for(let A=0;A<D;A++)if(game(D,L,A,t,e)!==w)throw Error([D,L,A,t,e,w]);

```
