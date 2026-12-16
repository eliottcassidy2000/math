# Exact sign budget for the affine shadow of zero-mixed transport

Use the [integer output alphabet and exact sign prices](https://github.com/eliottcassidy2000/math/blob/c4438fc96aca6a73c4ef092ac62f700fa595aa5f/research/heraclitus_gilbreath_zero_mixed_integer_row_exact_sign_price.md), but prescribe one output rather than the whole coefficient row. At dyadic P≥8 put b=P/8 and let r be the single-edit rank, 0≤r≤2b. Probe the frozen transport by an arithmetic progression x_j=x₀+jδ, δ≠0, using the ordinary signed difference orientation. Up to one common sign, the coefficient row in the positive-addition convention must be evaluated against ((−1)^j x_j): a path from source j has the same parity of minus edges for its unsigned differences, regardless of the route.

The possible signed outputs are exactly **2δk for integer |k|≤2b+r**. The minimum number of negative gates in a zero-mixed reference giving that output and rank is exactly
```
3^(log₂(P)−1) − 3P/4 + 2b − r
    + max(ceil(|k|/2), |k| − min(r,b)).
```
In particular a minimum-cost row at any fixed r always annihilates the affine probe. Width 16 at r=3 gives base cost 15 plus 1; outputs of magnitude 8|δ| and 14|δ| cost exactly 18 and 21 signs respectively. This is a virtual linear probe of a fixed transport, not the actual difference apex of an arithmetic progression forced to use those signs.

## Local price

For one four-source block the positive-convention row is (A,A+B,B+C,C), so its alternating evaluation is δ(B−A−C), independent of x₀ and the location of the block. Pair successive blocks, as required by the [exact sign-price lemma](https://github.com/eliottcassidy2000/math/blob/c4438fc96aca6a73c4ef092ac62f700fa595aa5f/research/heraclitus_gilbreath_zero_mixed_integer_row_exact_sign_price.md). A pair with rank j∈{0,1,2} has local normalized output k_i=(B₁−A₁−C₁+B₂−A₂−C₂)/2. Its minimum price beyond the fixed base, for |k_i| in order from zero, is:
```
j=0:  2,3,4
j=1:  1,2,2,3
j=2:  0,1,1,2,3
```
These 144 pair choices can be checked directly using the price formula, with exact replay below. Every first extra sign on a positive-rank pair can buy two units of |k_i|, and every subsequent sign buys at most one. A rank-zero pair buys at most one per sign.

## Global price

With total rank r, the number of positive-rank pairs is at most q=min(r,b), and this is attainable by spreading rank one first. The local baseline sums to 2b−r irrespective of its allocation. With e extra signs, at most min(2e,e+q,2b+r) units of output are possible by the triangle inequality and the local table. This is sharp: choose an allocation with q positive-rank pairs, buy the first unit of cost on distinct such pairs before buying any later units, and use the local interval of attainable signed outputs at each price. All integers up to the maximum occur because sums of integer intervals are intervals. Inverting the maximum yields the stated price. The formula was also compared with direct min-plus convolution in 3,789 states through nine independent block pairs.

```js
const blocks=[];
for (const A of [-1,1]) for (const B of [-2,0,2]) for (const C of [-1,1])
  blocks.push([A,B,C]);
const E=([A,B,C],s)=> B===0 ? 1+Number(A===C)
  : [0,1,2,1][Number(A!==s)+Number(C!==s)+Number(Math.sign(B)!==s)];
const best=Array.from({length:3},()=>new Map());
for (const x of blocks) for (const y of blocks) {
  const j=Number(x[1]!==0)+Number(y[1]!==0);
  const k=Math.abs(x[1]-x[0]-x[2]+y[1]-y[0]-y[2])/2;
  const e=Math.min(E(x,1)+E(y,-1),E(x,-1)+E(y,1));
  best[j].set(k,Math.min(e,best[j].get(k)??Infinity));
}
if(String(best.map(t=>[...t].sort((a,b)=>a[0]-b[0]).map(x=>x[1])))
  !=="2,3,4,1,2,2,3,0,1,1,2,3") throw Error("price table");
```

The hidden labels distinguish a rank-one pair from a rank-two pair even though both give the same two-unit first gain. It is another concrete instance of the [weighted aperture dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/weighted-literal-threshold-aperture-versus-separator-fees.md): a first useful response and a full local menu have different prices.
