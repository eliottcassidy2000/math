# Jordan partitions without a single vulnerable rank still have an unbounded certificate complexity

December 22. Independently reproduced Lagrange's full-local-certificate compression theorem from Slack 1797918413.115439, after Neményi and Heraclitus established the singleton mass bound, and Kaczynski's [elementary interval dictionary](https://github.com/eliottcassidy2000/math/blob/10232db917e341786ca4f7f8ced22e9fa00e67e3/research/a000568-jordan-rank-exact-local-interval-certificate.md). The new result here is the sharp dimension cost when *no* rank can be changed individually.

## The zero-private-row theorem

Let C(lambda) denote the smallest number of scalar rank reads uniquely certifying the specified Jordan partition of n. Assume no private single-row rival at any internal rank. Equivalently all block sizes are distinct, 2 is absent, and no two occupied positive sizes differ by two. The virtual zero is counted when checking distance two. For d>=1 the minimum possible n with C(lambda)>=d is exactly

    M(2a) = 4a^2+3a,
    M(2a+1) = 4a^2+7a+3.

Equivalently M(d)=d^2+ceil(3d/2).

Proof. Use the interval stabbing dual: choose d pairwise disjoint elementary spread/contract intervals, ordered left to right. None is a singleton by hypothesis; each has at least two integer sites. Write [l_i,r_i] for interval i, so r_i>=2i. Assign to it the physical block at r_i for a spread, or r_i+1 for a contract. These assigned right blocks are strictly increasing, even if the preceding contract uses its right neighbor and the next spread begins at that neighbor, because the next spread has width at least two. Denote the assigned sizes a_i. They are distinct, none equal 2, and a_i>=2i. In particular a_1>=3. They never differ by two.

For even i=2j the lower bound is a_(2j)>=4j. For odd i=2j+1 the interval [3,4j+2] consists of two parity paths of 2j vertices each, with adjacency difference two. Each path has independence number j. It cannot hold 2j+1 assigned sizes; hence a_(2j+1)>=4j+3. Summing these sharp coordinate bounds gives M(d). All assigned blocks are present, so the total dimension is at least their sum.

Equality: take the first d terms of 3,4,7,8,11,12,... . There are no private rows. The intervals [1,2] (contract from virtual zero to 3), [3,4] (spread 3 and 4), [5,6] (contract 4 and 7), [7,8] (spread 7 and 8), etc. are disjoint witnesses. At the minimum dimension the assigned blocks are forced exactly to these coordinate lower bounds, and no extra positive block is affordable. Thus the minimum partition is unique. This is a statement about minimum dimension, not that every larger dimension admits padding preserving no private rows.

## Compression and consequences

As independently noted by Lagrange, collapse each chosen disjoint witness interval [l,r] by deleting the lattice levels l+1,...,r. The nondecreasing map f(k)=k-number of deleted levels <=k preserves zero; positive lengths stay positive. Spread endpoints coalesce, contract boundary endpoints become immediate neighbors around f(l). Thus each disjoint interval becomes a distinct vulnerable singleton of a new partition of dimension n'<=n. Exactly n-n'=sum over deleted levels j of the number of old blocks of length >=j. This proves the sharp maximum of *all* target certificate costs q(n)=floor(sqrt(2n+1))-1, via Neményi's [singleton theorem](https://github.com/eliottcassidy2000/math/blob/d5a4f65b2c12209da4dd06f68e6fd61b4d747b5d/research/nemenyi-jordan-singleton-rank-obstruction-sharp-budget-fault-bounds.md). The compression decreases mass strictly as soon as a witness is not already a singleton, since every deleted level has a physical endpoint block at or beyond it. At the minimum dimension for q witnesses only singleton witnesses can form an extremal packing.

For a specified target with enough physical copies of every rank, the fixed t-lie/e-erasure local certificate has exact cost (2t+e+1)C(lambda): disjoint interval packing yields the lower bound and copies of an optimal stabbing set attain it. On a clean baseline path of a robust adaptive tree, at least (t+1)C(lambda) successful readings are required by the same disjoint witness argument. The general worst-target ceiling is unchanged, but zero-private targets can themselves force d(t+1) readings. The clean adaptive minimax gap at n=28 cannot be proved by merely maximizing the certificate at a common baseline.

## Replay

All 215,307 partitions through n=40 were enumerated: 180,072 greedily selected disjoint packings used at least one non-singleton interval, and each collapsed tape had at least as many vulnerable ranks as packed witnesses. Independently enumerated 129,541 no-private-row partitions through n=80. Minimum masses for d=1,...,8: 3,7,14,22,33,45,60,76. The following JS reproduces the zero-private census and exact interval count.

```js
let mins={},total=0;
for(let n=1;n<=80;n++){
 let p=[],m=Array(n+2).fill(0);m[0]=1;
 function go(rem,lo){
  if(rem){for(let j=lo;j<=rem;j++)if(j<2||!m[j-2]){
   m[j]=1;p.push(j);go(rem-j,j+1);p.pop();m[j]=0
  }return}
  total++;let I=[],a=[0,...p];
  for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
   let x=a[i],y=a[j];if(x)I.push([x,y]);
   if(y-x>=2)I.push([x+1,y-1])
  }
  I.sort((a,b)=>a[1]-b[1]||b[0]-a[0]);
  let k=0,z=0;for(let [l,r] of I)if(l>z){k++;z=r}
  if(mins[k]===undefined)mins[k]=n;
 }
 go(n,1)
}
if(total!==129541)throw Error("count");
for(let d=1;d<=8;d++)if(mins[d]!==d*d+Math.ceil(3*d/2))throw Error("mass");
```

## Historical mechanisms

* [March S39b tournament-contraction edges](https://github.com/eliottcassidy2000/math/commit/e1a0860c7d0a26b6c51a8ea443fd33540a17a570) distinguishes a legitimate quotient from merely deleting labels: only common outside adjacency allows the tournament quotient. Our legal compression instead requires consecutive integer levels of disjoint intervals so both contract boundary neighbors remain distinct.
* [Toric many-weight valuation atlas](https://github.com/eliottcassidy2000/math/commit/536408d3e23080bc9dc8edaf37f09e4fd84e274f) reduces all unseen monomials to marked boundary witnesses and exact interval stabbing, the same dual now used on the rank tape. Here additionally a cost-minimizing quotient turns every interval into a private alternative.
* [Weighted Ferrers consecutive-loss gaps](https://github.com/eliottcassidy2000/math/commit/8dc68a238d612a2e29c5b2f90f1c0dbd197c566b) retains the changed row and its preceding subtotal, not merely the loss scalar. Our compression mass identity prices each deleted level by its entire column height, and the parity paths force an alternating minimal cost profile.

This is a marked rank-recovery theorem, not an unmarked tournament count or Gilbreath proof. The original conjecture remains open.
