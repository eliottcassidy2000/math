# Exact charge support for a marked block cuts 37 degree-57 profiles

Conditional on the degree-57 Moore graph, the [mixed variance screen](https://github.com/eliottcassidy2000/math/blob/ee05588ac39e03315e2d51ccc78d6e68cfa116b3/research/moore-57-52-pin-budget-second-moment-profile-screen.md) and [integral projection screen](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/research/moore57-first-budget-52-mixed-pin-screen_20261215.md) leave the first imposed budget at 52. The [marked-block parity hole](https://github.com/eliottcassidy2000/math/blob/44546234eaa0f5f29dd5f9d121a61738540f7499/research/weil-moore-marked-block-parity-hole-in-first-pin-budget.md) suggests checking individual outside partitions rather than only the two scalar overlap inequalities. An exact charge-support calculation removes 37 triples from the newer screen.

| Moves | Unchanged | Before named partition cut | After |
|---:|---:|---:|---:|
|50|2|262|252|
|51|1|513|504|
|52|0|836|818|

The survivor and largest-block envelopes do not change. Nor does the conditional 52–56 interval.

Let k be movers, t the size of a chosen largest common-neighbor block and m=k−t. Each pair of movers belongs to exactly one common-neighbor block. For each mover in the chosen block, the other blocks meeting that mover partition the m outside movers into parts j∈{1,…,t−1}; no such block can meet the chosen block twice. These t partitions contribute exactly tm units to the duplicate-deletion charge and use some number x of outside pairs. Compute the possible pair totals for **one** partition, with part j consuming binom(j,2) pairs, then sum those sets t times and discard totals larger than W=binom(m,2). The remaining W−x outside pairs must be consumed by blocks disjoint from the chosen block. An off-block of size j uses binom(j,2) pairs at charge j−1. Unbounded coin-change with a Boolean cost mask computes all those charges exactly; add the fixed cost t−1+tm. Checking membership, rather than just the minimum, removes an extra profile in each mover count. We deliberately do not require the abstract block choices to be jointly embeddable as a named pair design, much less a Moore graph. This is a necessary test.

Example: 52 moves, 613 survivors and largest block seven give D=379. The scalar inequalities pass, but this marked partition test needs at least 389 duplicates. The capacity distinction is like the [positive Ferrers allocation](https://github.com/eliottcassidy2000/math/blob/a35e93704fb0b1b87624e640805ed55b4bd753ec/research/determinant-cover-positive-ferrers-read-semigroup.md): having totals does not ensure individual rows can be filled with the permitted part sizes.

The function below accepts the input screen's rows [moves,survivors,largestBlock,...] for budget 52, retaining surviving and failed triples separately. It can also be run on the older table; with its looser input the counts after the cut are 262, 525, 845.

```js
function screen52(rows){

function charges(k,t){
 const m=k-t,W=m*(m-1)/2, one=Array.from({length:m+1},()=>new Set());one[0].add(0);
 for(let j=1;j<t;j++)for(let l=j;l<=m;l++)for(const x of one[l-j])one[l].add(x+j*(j-1)/2);
 let s=new Set([0]);for(let i=0;i<t;i++){const z=new Set;for(const x of s)for(const y of one[m])if(x+y<=W)z.add(x+y);s=z;}
 const costs=Array(W+1).fill(0n);costs[0]=1n;
 for(let j=2;j<=t;j++){const a=j*(j-1)/2;for(let b=a;b<=W;b++)costs[b]|=costs[b-a]<<BigInt(j-1);}
 let mask=0n;for(const x of s)mask|=costs[W-x];return mask<<BigInt(t-1+t*m);
}
const cache=new Map,by={};
for(const [k,r,t] of rows){let key=k*100+t;if(!cache.has(key))cache.set(key,charges(k,t));const D=r-3250+57*k+52,pass=((cache.get(key)>>BigInt(D))&1n)!==0n;
 const a=(by[k]??={passes:[],fails:[]});a[pass?"passes":"fails"].push([k,r,t,D]);}
return by;
}
```
