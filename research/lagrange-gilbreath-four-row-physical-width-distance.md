# Four shallow Gilbreath rows: exact physical width law

The [two-row width staircase](https://github.com/eliottcassidy2000/math/blob/5d7eef2dfed34c20acbd2f675ecb8f45f82fe1fb/research/euler-gilbreath-two-row-lane-all-distance-staircase.md) and [three-row law](https://github.com/eliottcassidy2000/math/blob/365187ec35edd1d2918d198e91d4a6ff2503f850/research/lagrange-gilbreath-three-row-exact-physical-width-distance.md) count distances of the entire physical palette, independently of how efficiently it can be queried. The fourth row is genuinely different: its Pascal mask is a four-consecutive-phase XOR, no longer a graph edge. Nevertheless the minimum still has an adjacent-pair certificate.

Let h≥8 be even and let L be the number of starting cells of a full even-parity h-phase fibre. Observe all available reports in the first four (shortening) rows: singleton, adjacent pair, span-two pair, consecutive four. Then the complete-bank distance is

    L≤h−2: 0.
    L=h−1: 4.
    L=qh+r, q≥1, 0≤r<h:
      min(L, 10q + τ(r)),
      τ(0)=−4, τ(1)=−2, τ(2)=−1, τ(h−1)=4,
      τ(r)=0 for 3≤r≤h−2.

For the [actual eight-phase depth-25 fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), stopping at depth 28 gives distances at widths 7,…,15 of **4,6,8,9,10,10,10,10,14**. In these four rows, four wrong reports are first feasible at width 10 (instead of 15 at depth 27). Six wrong reports become feasible at width 15, where three rows cannot correct six. These are information-theoretic feasibility results, not minimum query budgets, and they recover parity only.

## One-period minimum

For a nonzero even phase difference U, let B(U) be its score on one complete period of the first three rows and W(U) its fourth-row score. For a proper U, the squared-cycle cut proof gives B(U)≥|U|+6. The weight W is even, because each coordinate occurs in four masks. On an adjacent pair W=2; on a pair at cyclic distance two W=4; at distance three W=6; at greater distance W=8. (At h=8 the two length-four arcs at separation four are disjoint.) Thus adjacency has complete score ten, and any other pair has more.

For |U|≥4, the complete score could be ten only if |U|=4, the squared-cycle cut has size six, and W=0. In that last case consecutive four-mask equations imply x_j=x_(j+4), and the repeating four-block has even weight. For even h≥8, a nonzero such word of weight four must have h=8 and consist of a repeat of a weight-two four-block. An adjacent pair in that repeated four-block gives squared-cycle cut twelve; an opposite pair gives cut eight. Neither gives six. Consequently only adjacent pairs attain ten among proper even differences; every other proper score is even and at least twelve. The all-ones difference is handled separately and scores exactly L at any finite width.

## Boundary corrections

Compare to q complete periods on a proper difference.

- **r=0**: six reports are missing, one adjacent, two span-two, and three four-masks. Nonminimum periodic words still score at least 12q−6≥10q−4. An adjacent pair loses at most four: if the missing adjacent report is changed, its support must be {0,1} or {h−2,h−1}, and each changes exactly four deleted reports. Otherwise at most two span-two and two four-masks are changed. The adjacent pair {0,1} attains the bound.
- **r=1**: the missing reports are one span-two and two consecutive four-masks; one base report is added. Nonminimum words score at least 12q−3. Each adjacent pair has just two changed four-masks, four cyclic start positions apart, so cannot hit both consecutive deletions. The pair {1,2} loses exactly two and does not use the added base report.
- **r=2**: only one four-mask is deleted; there are additional base/adjacent reads on the two-cell prefix. The pair {2,3} changes that missing mask and none of the new reports.
- **3≤r≤h−2**: the bank adds precisely the four-row readouts within the r-cell prefix. The pair {r,r+1} avoids them.
- **r=h−1**: a proper even U must meet the prefix. Added score from the first three rows is at least four unless that meeting is a singleton at a prefix endpoint: a singleton in the interior has at least three pair edges, a two-element set cuts at least two edges in the square of a path (every edge belongs to a triangle), and a three-element proper set cuts at least one. In the endpoint singleton case, the added fourth row contributes one. The pair {h−1,0} attains four. This argument also proves the L=h−1 case with no complete period.

If L≤h−2 two phases are invisible, so distance is zero. For any wrong-report budget e and announced erasure budget s, reading the whole bank works iff the displayed distance is at least 2e+s+1; a closest pair gives indistinguishable answers against any adaptive policy below that threshold.

## Replay
```js
function F(h,L){if(L<=h-2)return 0;if(L===h-1)return 4;let q=Math.floor(L/h),r=L%h;return Math.min(L,10*q+(r===0?-4:r===1?-2:r===2?-1:r===h-1?4:0))}
const parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p};
let tests=0;for(let h=8;h<=16;h+=2){
 let mins=Array(3*h+1).fill(Infinity);
 for(let x=1;x<1<<h;x++)if(!parity(x)){
  function bit(j){return j<0?0:x>>(j%h)&1}
  let w=0;for(let L=1;L<=3*h;L++){let j=L-1,b=bit(j);
   w+=b;
   if(j>=1)w+=b^bit(j-1);
   if(j>=2)w+=b^bit(j-2);
   if(j>=3)w+=b^bit(j-1)^bit(j-2)^bit(j-3);
   mins[L]=Math.min(mins[L],w);
  }
 }
 for(let L=1;L<=3*h;L++){if(mins[L]!==F(h,L))throw Error([h,L,mins[L],F(h,L)]);tests++}
}
console.log(tests);
```
