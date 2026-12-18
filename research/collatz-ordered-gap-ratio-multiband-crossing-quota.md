# Collatz gap chains spend the same width in every dyadic band

This strengthens the [ordered-gap argument](https://github.com/eliottcassidy2000/math/blob/35ea5ed9f011535640032cead5f6d21c355ccb27/research/collatz-ordered-gap-graph-dyadic-band-exclusion.md), its [convex one-band budget](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md), and the [marked halving-chain bound](https://github.com/eliottcassidy2000/math/blob/89bb1b598e59e5371f20614fb6ab222f2e5ee012/research/collatz-marked-gap-chain-exact-primitive-width.md). It adds one relation the chain vector alone does not encode: **both of its endpoints follow real Collatz orbits in the same band**, so an early gap cannot be arbitrarily small relative to its terminal gap. The conditional numbers below use [Banthia's 447 candidate periods and stated trajectory inputs](https://github.com/anotb/collatz-density/tree/main/cycles), not an independent verification of that upstream computation.

## Every gap in a chain has a common cost floor

For an accelerated odd orbit T(x)=(3x+1)/2^a, let a gap chain have l gaps, with positive even lengths g_j and left endpoints x_j, all in [b,2b). Each good step has both endpoints on the same branch, so g_(j+1)/g_j=3/2^a. The corresponding left endpoint ratio has the extra factor 1+1/(3x_j). Hence for j<t,

```
g_t/g_j = (x_t/x_j) · product_(i=j to t−1) (1+1/(3x_i))^(−1) < 2.
```

The terminal gap is divisible by 2·3^(l−1). Every preceding even gap is strictly greater than the odd integer 3^(l−1) and thus at least 3^(l−1)+1. Therefore the total width spent by one chain is at least

`C(l)=(l+1)·3^(l−1)+l−1`.

This applies in **every** dyadic band, not only the first band. It is stronger than 2(3^l−2^l) for l≥3, and equal for l=1,2.

For n gaps and at most p paths, let F(n,p) be the balanced-chain cost: replace p by min(n,p), write n=pq+r, and use (p−r) C(q)+r C(q+1). Set F(0,p)=0. Convexity of C and C(0)=0 imply that splitting reduces cost and equalizing path sizes minimizes it. The graph argument of the linked ordered-gap proof applies unchanged to [b,2b) for any b=2^j m, with m the global cycle minimum: an in-band edge uses a=1 or 2, ordered with one branch cut, and e exits plus e entries give no more than 3e+1 paths.

## Two exact tests

Write k for the number of odd sites and h for the number of halvings, and D=h log 2−k log 3. If s sites are outside the first dyadic band, the cycle identity gives

`3 m D < k−s/2`,

because each outside site contributes at most half the reciprocal contribution of a site at the minimum. In particular

`6 D·F(k−s−1,3s+1) < 2k−s`.

If the entire cycle lies in the first w dyadic bands and E is the number of moves that switch bands, then its within-band gaps number at least k−w, and their paths number at most 3E+w: each switch is an exit exactly once. Pooling all chains loses no width budget since the combined widths are (2^w−1)m. Therefore

`3 D·F(k−w,3E+w) < (2^w−1)k`.

This is genuinely a transition quota, not a population quota. A cycle could have many high sites but spend a long time there after very few crossings. The test limits that behavior if its overall range stays within w dyadic bands. Neither inequality implies nonexistence of a candidate period.

## Exact arithmetic on the 447 rows

Using the same rational logarithm enclosure as the convex one-band note, the minima over all rows are:

| Test | Minimum necessary count |
|---|---:|
| Sites at or above 2m, no maximum-height restriction | 44,202,660,506,035 |
| Band-changing steps, if the whole cycle fits in [m,4m) | 43,315,357,505,866 |
| Band-changing steps, if it fits in [m,8m) | 42,302,738,041,735 |
| Band-changing steps, if it fits in [m,16m) | 41,566,333,086,591 |
| Band-changing steps, if it fits in [m,256m) | 38,611,946,543,286 |

Each minimum is attained as a threshold of the inequality on the lowest listed period, not as a witnessed Collatz cycle. For binary search the first test is monotone: F(n,p)/n decreases when n decreases (convexity) or p increases (splitting), and n/(2k−s) also decreases with s. The second is directly monotone by splitting.

### Replay with the published lengths.csv

```js
const S=10n**65n;
function I(d){
 let l=0n;for(let j=0n;j<70n;j++)l+=2n*S/((2n*j+1n)*d**(2n*j+1n));
 const den=141n*d**139n*(d*d-1n);
 return [l,l+70n+(2n*S+den-1n)/den]
}
const [a]=I(3n),[,b]=I(2n);
function F(n,p){
 if(!n)return 0n;
 p=p>n?n:p;const q=n/p,r=n%p;
 const f=l=>(l+1n)*3n**(l-1n)+l-1n;
 return q>200n ? 3n**200n : (p-r)*f(q)+r*f(q+1n)
}
let rows=0,best=Array(5).fill(10n**30n);
for(const line of csv.trim().split(/\r?\n/).slice(1)){
 const [N,k,h]=line.split(",").map(BigInt),D=h*a-k*b;
 if(D<=0n||3n**200n*3n*D<=255n*k*S)throw Error("precision or cutoff");
 for(const [i,w] of [0n,2n,3n,4n,8n].entries()){
  const ok=x=> w===0n ? 6n*D*F(k-x-1n,3n*x+1n)<(2n*k-x)*S
                       : 3n*D*F(k-w,3n*x+w)<(2n**w-1n)*k*S;
  let lo=0n,hi=k-1n;
  if(!ok(hi))throw Error("search endpoint");
  while(lo<hi){let mid=(lo+hi)>>1n;if(ok(mid))hi=mid;else lo=mid+1n;}
  if(lo<best[i])best[i]=lo;
 }
 rows++;
}
if(rows!==447||best.join()!=="44202660506035,43315357505866,42302738041735,41566333086591,38611946543286")throw Error("census")
```

The main mark is the ratio of endpoints in a common band, which is absent from the independent affine comparison equations. The multiband version counts each real crossing once, then charges its ability to break paths globally rather than assuming that uncertainty can be reset independently in each band.


## Stronger replay with suffix divisibility

The [suffix-halving argument](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md) works in every dyadic band as well: for each suffix of j edges, the ratio of the left endpoints is <2, so the total suffix halving count is at least floor(log_2(3^j)). Thus replace C by C_*(0)=0 and C_*(l+1)=3C_*(l)+2·2^floor(log_2(3^l)). Its convexity follows directly from the recurrence. Keep both the reciprocal weighting and multiband crossing count above. The strengthened minima on the same 447 rows, in the same order, are
`44,677,182,487,845; 43,769,552,912,892; 42,830,514,254,799; 41,920,571,374,634; 38,941,804,218,467`.

To reproduce, compute costs[0]=0; for j=0,…,200 set `costs[j+1]=3n*costs[j]+2n*(1n<<BigInt((3n**BigInt(j)).toString(2).length-1))`. In F replace f(l) by costs[Number(l)] for q≤200 and change the final expected string. The upper cutoff guard still applies. This composes the suffix bound with actual crossing counts, rather than counting only outside visits.


## Return-edge debit: disjoint from the low–high pairs

The [low–high pairing](https://github.com/eliottcassidy2000/math/blob/6d03377be793a9120fecdc81552f24ebaa55acc3/research/collatz-cycle-low-high-pairing-tightens-packed-gap-bound.md) admits a sharper charge because none of its pairs leaves the first band. A source with 3x+1<4m must take one halving, and its image is below 2m. Both sites are inside; the two weights m/x in a pair sum to at most 5/3. An unmatched in-band site weighs at most 5/6 for m≥3, whereas every exterior site weighs at most 1/2. Thus with e entries and s exterior sites the initial ceiling is 5(k−s)/6+s/2.

For each return from an exterior source x to an interior target y, its exponent is at least 2. If it is 2, then y≥3m/2 and y belongs to no low–high pair: y is not low and its unique incoming edge is not a one-halving edge. Charge the saving from 5/6 to 2/3 at y. If it is ≥3, then x≥(8m−1)/3; charge the saving from 1/2 to 3m/(8m−1) at x. All charged sites are distinct (and the two cases charge opposite sides of the band), and each saves at least 3/25 when m≥10. The new ceiling is

`3mD < 5k/6 − s/3 − 3e/25`.

This is a debit for **entries**, not the [exit-source debit](https://github.com/eliottcassidy2000/math/blob/ddc6c40bd92f9f167c0f2f351eb25d2c80c09497/research/weil-collatz-suffix-width-with-exit-debit.md); adding them without checking overlaps would not be justified.

In exactly two possible bands ([m,4m)), the number of transitions is 2e and s≥e. The new upper bound is then `3mD < (125k−68e)/150`. Combine with the width lower bound for k−2 gaps and at most 6e+2 paths. One can use either ordinary or logarithmic packed width: the logarithm of the right/left endpoint ratio decreases along a good gap chain and its terminal value exceeds 3^(l−1)/b inside [b,2b). Accordingly a chain of length l pays at least l·3^(l−1) in width units b times log width. This gives the same pooled comparison with the right side multiplied by log 2.

Using the better of the suffix cost and this logarithmic test as separate necessary inequalities, the exact 447-row replay now gives **44,058,036,724,654 band changes** if the cycle stays below 4m, or **44,972,471,010,129 high sites** without a maximum-height assumption. For the first-band replay, fix s and let e range from zero to s. On each quotient interval `q=floor((k−s−1)/(3e+1))`, the balanced width and reciprocal ceiling are affine in e, so test the two integer endpoints. The cap 200 is protected by the same logarithm guard. In integer arithmetic use
* first-band: `450 D_scaled F(k−s−1,3e+1) < (125k−50s−18e) S`;
* two-band: `450 D_scaled F(k−2,6e+2) < 3(125k−68e) S`.

For the logarithmic alternative use cost l·3^(l−1) and replace S on the right by the rational upper numerator for log 2. The first test is monotone for fixed e by the same cost-per-gap argument: n/(125k−50s−18e) decreases with s. The two-band test is also monotone by the corresponding cost-per-chain comparison while active, or by checking affine pieces in e. These are conditional shape bounds on the published table, not cycle exclusions.
