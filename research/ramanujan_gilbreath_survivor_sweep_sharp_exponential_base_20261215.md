# Sharp spacing for a joint Gilbreath sweep robust to every subsequence

The [guarded consecutive-prime sweep](https://github.com/eliottcassidy2000/math/blob/cc4e7410a042f5ab24d965e9570c9a18580f385f/research/gilbreath_simultaneous_depth_threshold_sweep_actual_consecutive_core_20261215.md) places K candidate marks before the sieve knows which ones survive. How small can the span be if every subsequence must give distinct positive within-row distances, jointly from gap row 0 through depth D? For fixed D≥1 put h=D+1. The **sharp exponential base is h**, even if the sign direction in each fold is allowed to depend on the surviving subsequence. More precisely the minimum integer span is between c_h h^K and O_h(K^(4h+4)h^K) for large K. This refers to robustness over *all* subsequences; it does not bound templates engineered for only the subsequences a finer sieve actually selects.

## Construction at base h

Use base marks h^i. On every subsequence, every signed forward difference of order q≤h is strictly positive. Pair alternating terms starting at the right. Each pair is nonnegative since the ratio of consecutive binomial coefficients is at most q and the consecutive mark ratio is at least h. If q<h the rightmost pair is strict. If q=h is even there is a positive singleton; if q=h≥3 is odd there is a strictly positive interior pair. Thus the gap-difference fold through depth D is the ordinary signed forward-difference row of order d+1 (with the harmless factor 1/2 for half-gaps). The last row need not be increasing.

For each fixed subsequence, twice a within-row distance is the absolute value of the edge stencil E^i(E^(j−i)−1)(E−1)^(d+1), i<j. Its order at E=1 and two endpoints distinguish the row and edge labels, and the rightmost coefficient is +1. Hence distinct edge stencils on that subsequence differ even up to sign. Embedding in candidate coordinates preserves this distinction. Across all subsequences there are O_h(K^(2h+2)) possible stencils: each is a pair of supported binomial stencils of length at most h+1. Forbid zeros of them and all nonzero pairwise sums and differences. There are O_h(K^(4h+4)) forbidden forms. Choose an integer Q exceeding that number, scale the marks by 2^(h+1)Q, and add independent integer jitters from 0 to Q−1. Each nonzero linear form excludes at most one choice of one jitter when the others are fixed, so the union bound proves existence. Scaling preserves the strict differences since each order-q stencil has coefficient 1-norm 2^q.

When D=0 this is just a Golomb ruler. The span is Θ(K²), not exponential. For an odd prime P between K and 2K (choose P≥3), the marks 2Pi+(i² mod P), 0≤i<K, separate the index difference first, and for a fixed nonzero difference s the residue of the quadratic increment distinguishes starting positions since 2s is invertible. Conversely the binom(K,2) distinct positive integers must fit inside the span.

## Why changing signs cannot improve the exponential base

A [strict turn in any row before the last](https://github.com/eliottcassidy2000/each-problem/blob/c4486b6af607c680fa43951a83d8b6534bc0eb57/gilbreath/threshold-sweep-turn-collision-exact-last-layer.md) gives a forced repeated distance across successive rows, and a zero pair distance also violates the requirement. Thus every row before D is strictly monotone on every surviving subsequence, though its direction is not assumed consistent in advance.

**Extract consistent signs.** Start with positive order-one differences because the marks are ordered. Assuming orders through q−1 already have consistent signs on every subsequence of the current prefix, set aside its last q+1 marks. For any subsequence of the rest, append those marks. Its fold row q−2 is the order-(q−1) difference times a global sign. This row must be strictly monotone when q≤h. The sign of its last neighboring comparison is determined by the reserved suffix, and hence fixes the sign of *all* order-q differences in the original subsequence, independent of its choices. Repeat for q=2,…,h. This removes only Σ_(q=2)^h(q+1) marks, a constant in K. The remaining prefix has one sign for each order across all subsequences.

**Normalize to positive.** Reverse the prefix order and negate its marks if necessary to make order two positive; order q is multiplied by (−1)^(q+1), so consistency is retained. Suppose q≥3 is the first negative order, with at least q+2 marks. Consecutive lower-order differences are positive, and the first order-(q−1) difference is at most the last ordinary gap in its stencil: repeatedly drop the subtracted positive lower difference. The first order-q difference, being a difference of positive order-(q−1) values, is greater than the negative of that gap. Replacing the rightmost mark a_q of this order-q stencil by a_(q+1) adds a whole ordinary gap, which is larger by order-two positivity. It makes the difference positive, a contradiction. Thus all orders through h are positive on the extracted list (for K sufficiently large with h fixed).

**Growth.** Translate its first mark to zero, and fix its first h−1 anchors a₀,…,a_(h−2). For j≥h−1 the stencil on these anchors followed by a_j,a_(j+1) gives a_(j+1)≥h a_j−C+1, where C=Σ_(i=0)^(h−2)(−1)^(h−i) binom(h,i)a_i. The initial seed satisfies C−(h−1)a_(h−1)=−Σ_(q=1)^(h−1) ∇^q a_(h−1)≤0, where ∇ is the backward difference on the initial consecutive list. Iteration forces span at least (h^(L−h)−1)/(h−1) on L surviving extracted marks. Since L=K−O_h(1), this proves the lower bound for the original unrestricted sign strategy.

## Prime transfer and replay

This replaces the coarse geometric templates in the existing [protected fixed-parameter prime sieve](https://github.com/eliottcassidy2000/math/blob/cc4e7410a042f5ab24d965e9570c9a18580f385f/research/gilbreath_simultaneous_depth_threshold_sweep_actual_consecutive_core_20261215.md). The same fixed tuple and fine boxes can be used: rescale the separated integer template and leave a strict margin for each bounded stencil. Neither a growing-K sieve nor the leading-one wall follows. The sign extraction is a mark-preservation argument, akin to the [guarded computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md), not a probabilistic claim about prime-gap chambers.

The following independent integer replay checked 48,218 subsequences of length at least two, 509,169 positive fold entries and 880,280 named distances. All large coordinates are BigInt; conversion to floating point can itself create false distance aliases.

```js
let subs=0, entries=0, edges=0;
for(let D=0;D<=5;D++)for(let K=D+3;K<=12;K++){
 const h=D+1,T=2n**BigInt(25+h);let state=321;
 const a=Array.from({length:K},(_,i)=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return T*(h===1?BigInt(i):BigInt(h)**BigInt(i))+BigInt(state>>>8);});
 for(let mask=1;mask<2**K;mask++){
  let b=a.filter((v,i)=>(mask>>i)&1);if(b.length<2)continue;subs++;
  let used=new Set();
  for(let d=0;d<=D;d++){
   b=b.slice(1).map((v,i)=>v-b[i]);
   if(b.some(x=>x<=0n))throw Error("sign");
   entries+=b.length;
   for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++){
    const z=(b[j]>b[i]?b[j]-b[i]:b[i]-b[j]);if(!z||used.has(z))throw Error("edge");
    used.add(z);edges++;
   }
  }
 }
}
console.log(subs,entries,edges);
```
