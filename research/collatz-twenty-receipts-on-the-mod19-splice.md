# Twenty-step reverse receipts on the mod-19 long splice

**Exact:** the published half-offset join boosts the bounded compiler on its own family from 247889 to 436278 successful larger-arm residue classes out of 531441. The mod-19 seam does not alter these counts. Neither result claims universal Collatz descent.

## Apply the compiler to both members, then use the actual join

Use the positive [half-offset splice](https://github.com/eliottcassidy2000/math/blob/69f50b889dbedd3f238c64a27da93278040faa87/research/collatz-long-first-meetings-after-fast-pair-ascent.md) with L≥16 and its dyadic guard on u modulo 512. Set U=8^L u/2. The smaller seed is U−5, the larger is 2U−5. Both follow at least 48 shortcut steps of repeated 110, the positive shadow of −5→−7→−10→−5. Thus both miss the forward 20-step test; this is not an estimate. The splice establishes a genuine common future, even while the large arm is still above its start.

Run the already published [20-step reverse compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md) on U−5 and 2U−5 separately. Modulo 3^12, the complete list of the four cases is:

```
                         neither   small only   large only   both
count across U mod 3^12    95163       188389       188389   59500
```

A small-only hit gives an *actual* distinct positive integer v<U−5<2U−5, whose forward orbit reaches the smaller seed in at most 20 steps and then reaches the large seed's specified common future. It is a valid dependency on a smaller seed, **not** a claim that the large arm drops in 20 steps. A large-arm hit can be used directly. The union is 436278/531441 (≈82.09%), up from 247889/531441 (≈46.64%); it recovers 188389/283552 (≈66.44%) of the direct misses on this family. Outside the family, no density or coverage is claimed.

The two ternary receipts are emphatically **not independent**. At residue U=0 mod 9 both pass in three inverse steps: reverse 110 sends any x≡−5 mod 9 to 8(x+5)/9−5 < x for x>5. Yet the marginal coverages multiply to a much higher both-count than observed. Every joint miss is at U=3 or 6 mod 9; the respective subtotals are 47783 and 47380. In contrast the binary admission guard and the common table modulus 19 are genuinely independent of the ternary outcomes, by CRT. In the [wrapped table seam](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md), requiring 19|u or its complement leaves exactly the same conditional census. The ten wrapped Ferrers layers carry no extra information about these receipt classes.

## The next seam digit and the square-sum contact

At aligned fast-pair boundaries put y=h+5s for the smaller height h, so the larger height is 2y−5s. The table sizes are M=4y−19s and N=8y−19s, with y advancing by R=9/8. If y=19z with 19∤z, the common quotient is always exactly 19, but the individual sizes take turns gaining higher divisibility. For a≥2, modulo 19^(a−1) the tests 19^a|M and 19^a|N respectively demand z=s/4 and z=s/8. R generates the unit group: its order mod 19 is 18, and 9^18−8^18≡152 mod 361 is nonzero, so the period mod 19^(a−1) is 18·19^(a−2). In the periodic continuation of the residue clock, each test fires once per period and they never fire together. The larger-table event precedes the smaller-table event by log_R(2), measured cyclically: 11, 245, 5033 at a=2,3,4 respectively. If 19²|y, neither gains even a second digit. Real ascents expose only their finite segment of this clock.

For the archived [square-sum contact search](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/square_sum_contact_step_bound_20261019.md), the direct transfer is to test the *sum of the two aligned heights*, not their table addresses: it is 3y−10s. On the plus rail the sum is 2 mod 3 and hence never a square, seam or no seam. On the minus rail with 19|y it is 10 mod 19, a nonsquare. Thus neither wrapped seam admits a square-sum edge between the aligned heights. This does not rule out square-sum contacts with third vertices or at the final join.

The old [quadratic −29/16 cycle](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/signed_collatz_rows_56_19_escape_20261204/README.md) has numerators −1,−7,5 over 4 and return derivative 35/8. Its previously observed 19/8 relation is with the **111** multiplier 27/8, after subtracting different base terms, not with 110's 9/8. Here 19 instead comes from the conversion M=4y−19s. These are distinct reasons to mark 19, not a conjugacy of the systems.

## An exact aliquot carry, but no second independent receipt

Write S(n)=σ(n)−n and n=2^a m with m odd, as in the [Lehmer-five driver note](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/collatz_aliquot_lehmer_five_20260927.md). Then
```
S(2^a m) = 2^a(2σ(m)−m)−σ(m),
S(2n) − 2S(n) = σ(m).
```
The aliquot half-offset correction is the entire odd-core divisor sum, not a universal constant. The shifted ladder is exactly dyadic at fixed m, but the odd core need not persist after applying S. A valid aliquot inverse check with a known core m would require (target+σ(m))/(2σ(m)−m) to be a nonnegative integer power of two. It is core-conditioned, rather than an independent ternary read. Even without the exact core there is a sharp warning: if r=v₂(σ(m)), the output valuation is min(a,r) when a≠r, and is strictly larger than a when a=r (a=0,m=1 gives S=0). Locking a valuation and proving a source-specific descent receipt are different operations.

## Replay of the new census
```js
const Q=3**12, P=Array.from({length:13},(_,i)=>3**i);
const pass=new Uint8Array(Q);
function walk(j,r,c) {
  if(2**j<P[r]) {
    const q=P[r];
    for(let b=0;b<j;b++) c=(c+(c%2)*q)/2;
    for(let v=c%q;v<Q;v+=q) pass[v]=1;
    return;
  }
  if(j<20){walk(j+1,r,2*c);walk(j+1,r+1,2*c+P[r]);}
}
walk(0,0,0);
const mod=n=>((n%Q)+Q)%Q, bins=Array.from({length:9},()=>[0,0,0,0]);
for(let u=0;u<Q;u++) bins[u%9][pass[mod(u-5)]+2*pass[mod(2*u-5)]]++;
const counts=bins.reduce((a,b)=>a.map((v,i)=>v+b[i]),[0,0,0,0]);
if(counts.join()!=[95163,188389,188389,59500].join()) throw Error("census");
console.log(bins);
```
