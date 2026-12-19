# Sharp coherent height for positive Gilbreath runs at all depths

This extends [Weil's depth-three bound](https://github.com/eliottcassidy2000/math/blob/79cf3114f4dbbf8009836b6f99821497a5edbf78/research/weil-gilbreath-strict-coherent-positive-run-sharp-height.md). Let d≥2, L≥1 and q≥2. Take n=L+d positive integer half-gaps. Require each of the first d−1 comparison rows to have one strict sign throughout, but allow the sign to vary arbitrarily across rows. Require the L depth-d outputs to be positive multiples of q. The minimum possible range of the input half-gaps is exactly

```
sum_{j=1}^{d−1} binom(n−1,j)
  + q sum_{i=L,L−2,L−4,...≥1} binom(i+d−3,d−2).
```

This is sharp on integer tapes. For prime windows it is a conditional-on-sign-coherence bound, not a conclusion about all consecutive primes.

## Integrate backward with the marks retained
Write x^(j) for the positive row after j rounds. A strictly monotone row reconstructed from its successor is either prefix integration from its minimum, or suffix integration from that minimum. Choosing the minimum 1 is always optimal when propagated coefficients are positive. For the top row the range is sum x_i^(1), so start with weights all 1 on row 1.

Suppose a row of length m carries weights w_1,...,w_m. Its minimum contributes sum w_i to the constant part. The next row's weights are either the m−1 nonempty proper prefix sums of w or the m−1 nonempty proper suffix sums, depending on the orientation. Sorted increasingly, the kth coefficient is in either case a sum of k entries. Therefore it is at least the sum of the k smallest old weights. Starting with ones, iterating this lower-envelope operation gives on row j the ordered list binom(i+j−2,j−1), i≥1. This simultaneously bounds each intermediate constant and each sorted deepest coefficient from below. The same orientation at all layers attains all the lower envelopes simultaneously (one may reflect the input to choose which end bears the small coefficients).

## The last row is a weighted path
On row d−1, all L+1 entries have the same residue mod q and adjacent entries are unequal. Every entry is ≥1. At least one of each adjacent pair is ≥1+q. The final weight list is monotone, since it is a list of proper prefix or suffix sums. Pair off adjacent entries from the heaviest end, leaving the lightest end unpaired if necessary. Every pair pays at least q times its smaller weight above the baseline where all entries are 1. These smaller weights, in increasing-order coordinates, have indices L,L−2,... . The lower-envelope binomial weights supply the displayed extra term. It is attained by alternating 1 and 1+q, putting 1 on the heaviest entry. This alternation makes every last output exactly q, so the disjoint-pair lower bound incurs no missing edge penalty.

For the baseline, all integration minima and all entries on the last retained row are 1. With consistent increasing direction, the first d−1 forward differences at the left boundary are all 1 and subsequent differences vanish. Newton summation then gives the stated sum of binomial coefficients for the range. This recovers the closed d=3 expression. For fixed d the height required for a long coherent positive run is of order q L^(d−1), with the exact finite parity correction retained above.

## Replay
The exhaustive check covers 3,096,768 orientation and last-row assignments, at d=2,...,8, L=1,...,7 and q=2,...,17. It includes three residue heights per cell, the subset needed to replay the optimizer: a level ≥3 can always be lowered to one of levels 0,1,2 avoiding its at most two neighbor levels, and the least positive residue is optimal.

```js
function choose(n,k){let m=1;for(let j=1;j<=k;j++)m=m*(n-j+1)/j;return m}
function formula(d,L,q){
 const m=L+1;let T=0;for(let j=1;j<d;j++)T+=choose(L+d-1,j);
 for(let j=m-1;j>=1;j-=2)T+=q*choose(j+d-3,d-2);return T;
}
function lift(b,d,s){
 for(let j=0;j<d-1;j++){
  const x=[1],r=(s>>j&1)?b.slice().reverse():b;
  for(const a of r)x.push(x.at(-1)+a);
  b=s>>j&1?x.reverse():x;
 }return Math.abs(b.at(-1)-b[0]);
}
function audit(){
 let t=0;
 for(let d=2;d<=8;d++)for(let L=1;L<=7;L++)for(let q=2;q<=17;q++){
  let best=Infinity;
  function go(a){if(a.length===L+1){for(let s=0;s<(1<<(d-1));s++){best=Math.min(best,lift(a,d,s));t++}return;}
  for(const n of [1,1+q,1+2*q])if(n!==a.at(-1))go([...a,n]);}
  go([]);
  if(best!==formula(d,L,q))throw Error([d,L,q,best,formula(d,L,q)]);
 }return t;
}
console.log(audit());
```
