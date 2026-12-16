# Variable-time Collatz first crossings are injective on short height bands

This answers a scoped version of the [fixed-time versus first-crossing question](https://app.slack.com/archives/C0CR5PHT4LR/p1797393922033509). Work on either positive magnitude rail, with shortcut T_s(x)=x/2 for even x and (3x+s)/2 at odd x, s=+1 or −1. Consider a forward orbit with no repeated state. For x in [X,X+L], X≥Y≥1, let tau(x) be its first time strictly below Y. Keep only hits with tau(x)≤K. The exit map is injective on these hits if
```
L/X + K/(3Y−1) < delta_K,
delta_K = min over 1≤r≤K, 0≤a≤r of |3^a−2^r|/max(3^a,2^r).
```
The condition is uniform in the seed and in the sign. It does not require that every starting point cross or that a given orbit ever enter the band.

## The collision certificate

Suppose two distinct band hits x,y have the same first exit. If their times agree, fixed-time injectivity of a nonrepeating orbit already forces equality. Otherwise, after swapping, x precedes y by r=tau(x)−tau(y)>0: cancel the common suffix using injectivity on this orbit. All heights along the r-step segment starting at x and before y are at least Y, because the exit from x has not yet happened.

Count a odd steps on that segment. Multiply the exact relative transitions:
```
log(y/x)=a log 3−r log 2 + sum over odd steps log(1+s/(3 x_i)).
```
Each correction has absolute value at most 1/(3Y−1). The band gives |log(y/x)|≤L/X, while |log(A/B)|≥|A−B|/max(A,B) for positive A,B, by integrating 1/t. Unique factorization gives delta_K>0 and the desired contradiction. One can lower the carry allowance to a/(3Y−1) for each candidate (r,a) separately, or use the exact logarithmic separation in place of the rational lower estimate.

In particular, at X=1,000,000, cutoff Y=500,000, and any exit horizon up to 128 shortcut steps, a translated band of length 2,000 meets the criterion. The gap is attained at (r,a)=(84,53) in the exact rational calculation. This is a verified sufficient band width, not claimed best for genuine orbits. It holds at every larger X with Y=X/2 and L≤X/500 as well, using the same K.

## Growing horizon

The [linear-forms theorem of Matveev](https://doi.org/10.1070/IM2000v064n06ABEH000314), applied to the two fixed rationals 2 and 3, gives effective constants c,C>0 with |a log 3−r log 2|≥c K^(−C) for the indicated r,a (the zero coefficient case is elementary). In particular if K≤A log X and Y is a fixed positive fraction of X, there is an effective constant c_A>0 for which band width L≤c_A X/(log X)^C gives injection for sufficiently large X. The carry term O(log X/X) is smaller than the nonzero multiplier gap. This uses the logarithmic version of the certificate, not a uniform claim that the elementary rational lower bound is asymptotically sharp.

The band cannot simply be omitted. On the plus rail the shortcut segment starting at 7 is 7,11,17,26,13,20,10,5. For the cutoff strictly below 6, both 7 and 10 first exit at 5; their clocks differ.

The result can be combined with [same-orbit translated occupancy](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md): on a band where the criterion holds, charge all bounded-time first-exit hits against the orbit capacity of the **actual landing set**, not a clock-multiplicity times that capacity. The whole landing range is [Y/2,Y), since each shortcut sends x≥1 to at least x/2. To improve the global exponent one would still need enough source coverage and sufficiently short landing intervals simultaneously.

## Archive crosswalk

- [October route-switch and Paley phase maps](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/checked_switch_phase19_20261004.md) suggest keeping the word and the endpoint mark together. Joining two *distinct sources with a common future* there does not establish a same-orbit injection here.
- [Repaired minimum-map renewal](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/collatz_renewal_source_20261011.md) warns that two first-exit clocks may not be substituted for a common duration. Here the excess clock is an actual segment of the same orbit.
- [Logarithmic Farey packing gauge](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/affine_smith_farey_ceiling_exact_logarithmic_packing_measure_20261210.md) suggests pricing near-resonance at the appropriate width instead of treating an irrational ratio as merely unequal. No packing result or statistical orbit law is used.

## Exact rational replay

```js
function gap(K){
 let top=1n, bot=1n, rr=0, aa=0;
 for(let r=1;r<=K;r++){
  const b=1n<<BigInt(r);let a3=1n;
  for(let a=0;a<=r;a++,a3*=3n){
   const high=a3>b?a3:b, low=a3>b?b:a3, num=high-low;
   if(num*bot<top*high){top=num;bot=high;rr=r;aa=a;}
  }
 }
 return {top,bot,rr,aa};
}
const u=gap(128);
if(u.rr!==84||u.aa!==53)throw Error('gap');
const X=1000000n,Y=500000n,K=128n;
function pass(L){return (L*(3n*Y-1n)+K*X)*u.bot < u.top*X*(3n*Y-1n);}
if(!pass(2000n)||pass(2001n))throw Error("finite certificate");
console.log(u);
```
