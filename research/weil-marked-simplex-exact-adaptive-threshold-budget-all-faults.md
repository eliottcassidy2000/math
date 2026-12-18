# Exact adaptive marked-simplex threshold budget for all sizes and faults

In the [marked simplex test](https://github.com/eliottcassidy2000/abstract-structures/blob/e20698b049d252225bc528c86d2cb042aee8d3e1/abstract-concepts/marked-simplex-threshold-distance-sharp-budget.md), the marked point is x*=(1,…,1) in {0,…,q}^q. The bad set contains the q corners q e_i and is contained in the union of the faces x_i=q. Accept the marked point and reject the bad set. For **all q≥2**, t≥0 bad bits and e≥0 flagged erasures, the exact adaptive budget is
```
2t + e + 2 + floor(t/(q−1)).
```
Distinct physical comparisons suffice; no rereads are needed. The fixed budget remains ceil(q(2t+e+1)/(q−1)). This extends [Riemann's sharp large-simplex case](https://github.com/eliottcassidy2000/abstract-structures/blob/9a0f4ba301c2d8acfb9d943313aeb60adfd24c50/concepts/exact-vs-noisy-traces/marked-simplex-adaptive-threshold-budget.md) to the small-simplex range and adds flagged erasures. At q=3 the full sequence starts 4,7,9,12,14,17 for t=1,…,6. In the actual first-join model it concerns the three-coordinate threshold test after the early heights are pinned, not the complete recovery cost of the evolving prime edge.

## Lower bound: wait on the marked transcript, then spend both lie budgets

Put f=floor(t/(q−1)) and K=t+1+f. Ignore the first e probes via flagged erasures. Return the truthful marked-point bit on the next K comparisons, normalizing it to 0 on each question. Every halfspace answer at the barycenter is shared by at least one corner; the preimages of both answers are convex. The total disagreement across all q corners therefore is at most (q−1)K. Some corner has paid d≤K−ceil(K/q)=t lies. Marked and corner can share the next t+(t−d) reports: on a disagreement, answer as the corner up to t times and as the marked point up to t−d times (on agreement use their common bit). If fewer disagreements occur this only helps. This constructs a common transcript through at least e+2t+1+f probes. If a strategy stops earlier on the path, the same surviving pair already prevents correct termination.

## Upper bound: omit the corner that has spent the most lies

For label i test
```
m Σ_(j≠i) x_j + x_i ≤ m(q−1)+1,
```
using a fresh integer m≥max(2,q−1) each time. A pass is 0. The marked point passes them all. At a point with x_i=q, every label other than i fails. At label i, a point with x_i=q passes exactly when the other coordinates sum to at most q−2, independent of m in this range. Hence any bad point's truthful word is the word of one corner, or is all ones; even multiple saturated coordinates cause no extra patterns. Erasures are skipped and spent comparisons are never reused.

Let a count reported ones, z reported zeros, and d_i count the disagreements with corner i across the nonerased transcript. On each read omit a corner with largest d_i, including dead corners. Stop as soon as marked and all bad points can no longer both be compatible. Before the first corner dies, set b_i=d_i−z. A zero subtracts one from the largest b_i; a one adds one to the largest. At all such times b_i≥−ceil(z/q). Indeed a new negative level −s can only be created by decrementing a maximum of −s+1. Just before this happens all b_i≤−s+1, and their sum is a−z, so the ensuing zero has index at least q(s−1)+1. This proves the bound by induction.

By the Kth zero some corner is dead: if none were, (q−1)K+a=Σ_i d_i≤qt, whereas (q−1)K−qt=q−1−(t mod (q−1))>0. From the first death onward always omit a dead label. All surviving corners' b_i then stay fixed, and their values at the death are no lower than −ceil(K/q)=−f−1 (a death on a one does not decrease any b_i). Thus all corners are dead by zero K+1. With 2t+2+f nonerased reports, either the marked point is dead (a>t), or there have been at least K+1 zeros, killing every corner and the all-ones pattern. This proves the worst-case upper bound.

On a clean marked transcript exactly K+1 reads are optimal, even if the full protocol protects against t lies: before that many zeros some corner can still agree after at most t lies, and the greedy labels are balanced when all replies are zero. Each flagged erasure adds one to both the bound and the available physical comparison list. This is a clean-versus-worst-case distinction, not a noisy reconstruction statement about other good points.

Hadamard independently obtained the same all-parameter formula with a simpler [rotate-only-on-zero policy](https://github.com/eliottcassidy2000/abstract-structures/blob/01ce21779fe95536f504da9abce8b708ea5fef7d/abstract-concepts/marked-simplex-exact-adaptive-all-widths.md). That policy directly balances the number of omitted occurrences among zeros, so it also gives d_i≥z−ceil(z/q) at every step. The argument above proves the separate largest-disagreement policy works as well.

## Finite check of the policy

The computation is a check, not a premise of the proof. It branches over both replies for every compatible prefix and merges states up to coordinate relabeling.

```js
function greedy(q,t) {
 const memo = new Map();
 function probe(a,z,D) {
  if (a>t || (D[0]>t && z>t)) return 0;
  const key=[a,Math.min(z,t+1),...D].join(",");
  if (memo.has(key)) return memo.get(key);
  const i=q-1;
  const A=D.map((x,j)=>Math.min(t+1,x+(j!==i))).sort((a,b)=>a-b);
  const B=D.map((x,j)=>Math.min(t+1,x+(j===i))).sort((a,b)=>a-b);
  const n=1+Math.max(probe(a,z+1,A),probe(a+1,z,B));
  memo.set(key,n);return n;
 }
 return probe(0,0,Array(q).fill(0));
}
for(let q=2;q<=10;q++) for(let t=0;t<=12;t++)
 if(greedy(q,t)!==2*t+2+Math.floor(t/(q-1))) throw Error([q,t]);
```

The geometric lower bound preserves a live simplex corner, while the strategy balances only the negative disagreement levels. Compare the [adaptive mirror certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/92eee73578e93e1bb408001049c6583eeca8acc3/abstract-concepts/gilbreath-adaptive-noisy-cap-worst-case-and-early-stop.md), where one fixed pair suffices to force the worst-case budget and feedback improves only early stopping, and the [exact additive pool](https://github.com/eliottcassidy2000/math/blob/9ea8ba8af6a63995ec394a2a1d2d1ceb1ddb48e8/research/gilbreath-first-join-optimal-finite-additive-pools.md), whose alphabet and certification cost are different physical resources.
