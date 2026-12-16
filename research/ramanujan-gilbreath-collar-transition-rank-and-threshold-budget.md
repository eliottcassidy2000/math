# Exact threshold-query price for an uncapped Gilbreath collar

The [permanent-hole analysis](https://github.com/eliottcassidy2000/math/blob/f622fe0148d454f2d70dc8f72bf578144eea4faf/research/gilbreath-collar-permanent-holes-and-quadratic-size-rank-summary.md) counts safe incoming heights without materializing their intervals. A related recursion counts **changes of verdict**, which determine the exact price of comparing the incoming integer against named thresholds.

For S_i, the safe set after i inverse folds, let b_i(x)=1[x∈S_i] and let T_i={x≥1 : b_i(x−1)≠b_i(x)}. The threshold address x means the query “incoming value < x.” Put A_i(t)=|T_i∩[1,t]|, zero for t≤0. Starting at S₀={0,1}, T₀={2}. At a fold of companion c,
```
T_i = {c+1−t : t∈T_(i−1), t≤c} ∪ {c+t : t∈T_(i−1)},
A_i(u) = A_(i−1)(c) − A_(i−1)(c−u)                 for 0≤u≤c,
A_i(u) = A_(i−1)(c) + A_(i−1)(u−c)                 for u≥c.
```
The two sets of thresholds occupy disjoint sides of the fold. On the reflected branch adjacent x−1 and x correspond to consecutive old entries c−x+1 and c−x, which is why the reflection has the +1. On the translated branch they have indices x−1−c and x−c. Each rank query has a single variable recursive call. Precompute the named constants A_(i−1)(c_i) in O(w²) arithmetic operations using O(w) storage; a rank query then takes O(w) operations, and a transition's address can be found by binary search on its rank. This compares with the earlier safe-cardinality summary: knowing how many inputs are safe does not tell how many times the verdict changes.

## Three exact physical-menu consequences

On incoming domain [0,M] there are r=1+A_w(M) consecutive verdict runs. Without lies, the exact adaptive comparison budget is ceil(log₂ r): each leaf is an interval and can cover at most one run, while comparing at a median transition splits the run list in half. The exact fixed budget is r−1, since every neighboring pair at a transition needs its separating threshold. The rank recursion computes these budgets even when the run count is exponential.

If each threshold can be read **only once**, one wrong report makes any nonconstant verdict undecidable, even with feedback. Two adjacent inputs of opposite verdict agree on every query except their common threshold. Answer there with one of their true bits; the other input uses up its single lie, and their transcripts can never differ afterwards.

If independent repetitions of a physical threshold really are available, the exact fixed price with e wrong reports is (2e+1)(r−1). Necessity follows from the same adjacent pair, which needs report distance 2e+1. Sufficiency follows because any two inputs with different verdicts straddle at least one transition. A calculation that merely reuses one noisy reading is not an independent repetition.

## Worst case and finite check

|T_i|≤2|T_(i−1)|, and equality holds whenever c_i≥max T_(i−1). Thus on a domain that includes the last transition, the worst clean adaptive price for w companions is exactly w+1, against 2^w fixed. At the other extreme an initial safe interval has a single transition and costs one clean comparison. The [persistent last unsafe half-height](https://github.com/eliottcassidy2000/math/blob/244f9a53000ee9ef17277e7153e058ac3443d909/research/ramanujan-gilbreath-cutoff-holes-never-heal.md) does not by itself specify the other transitions.

```js
let checks=0;
for(let w=0;w<=5;w++){
 const C=Array(w).fill(0);
 function step(i){
  if(i<w){for(let a=0;a<6;a++){C[i]=a;step(i+1)}return}
  let T=[2],max=1, rank=t=>+(t>=2);
  for(const c of C){
   const prev=rank, k=prev(c);
   rank=u=>u<=0?0:u<=c?k-prev(c-u):k+prev(u-c);
   T=[...T.filter(t=>t<=c).map(t=>c+1-t).sort((a,b)=>a-b),...T.map(t=>c+t)];
   max+=c;
  }
  const val=x=>{for(let j=w-1;j>=0;j--)x=Math.abs(x-C[j]);return x<=1;};
  const direct=[];for(let x=1;x<=max+2;x++)if(val(x)!==val(x-1))direct.push(x);
  if(direct.join()!==T.join())throw C.slice();
  for(let x=0;x<=max+2;x++)if(rank(x)!==direct.filter(t=>t<=x).length)throw [C,x];
  checks++;
 }
 step(0);
}
if(checks!==9331)throw Error("case count");
```

**Where the dictionary transfers.** The [triangle/pentagon physical cut examples](https://github.com/eliottcassidy2000/math/blob/25d426f99f22e3451ff5675dfc35d10dc71e8b82/research/physical-edge-one-lie-petersen-and-platonic-cut-budgets.md) likewise expose a fault-distance obstruction that adding more unrelated queries cannot repair. For intervals it is a unique effective threshold; for a graph it is the named edges of a small cut. The [many-slab distinct-site lever](https://github.com/eliottcassidy2000/math/blob/de49118d9080bbc8487ebb9be0095e18d7c547e8/research/gilbreath-many-slab-binomial-lever-distinct-sites.md) explains why separate locations are essential before adding information; here they must additionally address the same transition to protect it against a fault. Neither comparison simulates a prime gap or proves a uniform cap on actual collars.
