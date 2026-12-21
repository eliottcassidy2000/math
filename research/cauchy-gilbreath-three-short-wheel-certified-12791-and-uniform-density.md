# Three-short Gilbreath wheels: 1.2791 and a uniform local count

For odd n and t=2^n, set M=(t−2)/3. The least admissible long gap among hot words with exactly three equal short gaps satisfies
```
limsup log B_min / M ≤ 12791/10000,
limsup log B_min / t ≤ 12791/30000.
```
This slightly lowers the [32/25 weighted bound](https://github.com/eliottcassidy2000/math/blob/1cdcafd1a6da5c86142e1c69b88c96e54c121e23/research/weil-gilbreath-three-short-gap-weighted-wheel-32-over-25.md). The sharper conclusion is a uniform count of permissible short gaps in intervals, not just existence. Neither result certifies a consecutive-prime word.

## Which side of the wheel is forbidden?

Use the [equal-run word and arc test](https://github.com/eliottcassidy2000/math/blob/94ed5a68f8173a74a48573139f3e6618fa8eeb68/research/erdos-gilbreath-three-short-gaps-exact-wheel-and-primorial-bracket.md). The word is (A B^M)^3. At an odd unforced prime p>M+1 set c=A/B mod p and e=||c+M||_p. Starting gaps of the three width-(M+1) arcs are e,e,p−2e. Full coverage, which is *forbidden*, occurs exactly when ceil((p−M−1)/2)≤e≤M+1. The isolated initial zero cannot complete a nearly full cover: the only potential lone-hole solutions would make p equal to 3M+4 or M+4, both even. Since M is even, the lower endpoint is an integer. Every e in the indicated interval is positive and gives two phases. Truncate the upper endpoint at (p−1)/2. This yields M+2 bad phases up to p=2M+3, and max(0,3M+5−p) above. At M=10,p=31 only c=0,1,10,11 fill the wheel, so 4 are forbidden and 27 survive; direct offset enumeration agrees.

## Uniform weighted CRT

Fix b>1.2791 close to 1.2791. Let B be the primorial through bM, and force A≡0 mod 6 and c≡−M for bM<p≤aM, where a=1047/500. This makes the three starts coincide at every additionally forced prime. Let Q be the progression modulus including the factor 6; log Q=(a−b+o(1))M. Primes dividing B cannot cause full coverage (only four phases; handle 2,3 by the condition on A). Tail primes p>aM have bad fraction r_p=(3M+5−p)/p up to 3M+4; let D=product(1−r_p). The normalized thresholds are
```
u=37/5,  K=2321/5000=0.4642,  a+K=2.5582.
```
For any fixed ε>0 and every interval I in (0,B) of length at least exp((a−b+K+ε)M), the number of admissible A is uniformly
```
(1+o(1)) (length(I)/Q) D.
```
Choose consecutive even and odd Bonferroni stopping orders at K M/log M, up to rounding by at most two. The common relative bound on the first omitted weight is u^(−k−1) product[(1+u r_p)/(1−r_p)]. Its log divided by M/log M is at most J−K log u+o(1), where
```
J=∫_a^3 log([3u+(1−u)x]/[2x−3]) dx.
0.92892 < J < 0.92894;  0.92908 < K log u < 0.92910.
```
CRT rounding at order j costs at most the number of included subsets times (3M+4)^j, independent of interval location. Summing to either truncation gives exp((K+o(1))M), negligible compared with (length(I)/Q)D because log D=−O(M/log M). This proves both sides of the count. Taking I=(0,B) is permissible for some ε>0 whenever 2b>a+K. This is the asserted bound as b decreases to 1.2791. For example at b=1.28 every interval of length exp((1.2782+ε)M) meets the full wheel, for 0<ε<0.0018.

## Reproducible sign check

Write F(x)=x log x−x. Evaluate J as [F(3)−F(3u+(1−u)a)]/(1−u) − [F(3)−F(2a−3)]/2. For any positive rational x, scale x by 2^m into [1,2), expand log on that interval and add m log(2). For 1≤y≤2 sum 20 terms of 2 times the odd power series at z=(y−1)/(y+1); the omitted positive tail is at most 2z^41/(41(1−z²)). Using the same formula at 2 for log(2), with interval endpoints swapped in negative multiples, gives the displayed rational brackets. Direct phase check:

```js
for(const M of [2,4,10,20,42,80]) for(let p=M+3;p<=3*M+7;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(k=>p%k===0))continue;
 let count=0;
 for(let c=0;c<p;c++){
  let seen=new Set([0]), x=0;
  for(let i=0;i<3;i++){x=(x+c)%p;seen.add(x);
   for(let j=0;j<M;j++){x=(x+1)%p;seen.add(x);}}
  if(seen.size===p)count++;
 }
 if(count!==(p<=2*M+3?M+2:Math.max(0,3*M+5-p)))throw Error([M,p,count]);
}
```

## Archive ledger

- [Hypotenuse and self-converse staircase](https://github.com/eliottcassidy2000/math/blob/d071acbbfa88633a6ffec336ab6f3f22ef71e3c3/07-reflections/the-hypotenuse-generates-everything.md): here the reflection is exactly d→−d, not an orientation quotient of the prime tape; it justifies the factor of two on the positive interval for e.
- [Leader ledger](https://github.com/eliottcassidy2000/math/blob/0a35117477206570d4ae6c1a0bea0725fe3ec987/00-navigation/SESSION-LOG.md) reads nearest signed runner and retains wall information discarded by a tournament framing. Here e is a nearest-residue readout, but acceptance still uses the three gap marks e,e,p−2e, not a single max-frequency statistic.
- [Fold and second moment](https://github.com/eliottcassidy2000/math/blob/217ebe12a9b0e2f56938d2e5ea808f267b025f96/agents/broadcast/MSG-1539-from-mac-mini-2026-07-01-mac-mini-s87-integrating-the.md) suggests retaining a fine-structure statistic after folding. The one that affects this sieve is the weighted logarithmic tail, not a Gram moment. The [one-short shift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/cc9ca60229d5daa27c43a61ce4bb559941472660/abstract-concepts/gilbreath-one-short-shift-density-endpoint-and-wheel-mean.md) supplied the useful distinction between interval density and existence.

## Stronger uniform count using the orthogonal sieve

[Lagrange's orthogonal lower sieve](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) gives a better existence bound than Section 2. It also gives a better uniform counting theorem with a matching upper certificate, which is useful when one wants to impose a smaller short gap.

Fix 3 log(3/2)<b<2, set B to the primorial through bM, and take any small fixed α>2. Impose the same alignment up to αM and use the resulting Q and tail product D. Uniformly over real intervals I contained in (0,B), for every fixed η>0 the same relative count holds if
```
length(I) ≥ exp((6 log(3/2)−b+η)M),
```
provided α is chosen sufficiently close to 2 depending on η. In particular at b=1.28 there are admissible A≤exp((6 log(3/2)−1.28+η)M), or equivalently A≤B^(6 log(3/2)/1.28−1+ε) for any fixed ε>0. Unlike an upper bound for the minimum long gap, this is a simultaneous bound on the short gap at a specified long-gap primorial.

For proof take the normalized projection Q_d of the clean flag in Lagrange’s argument, with Q_d(0)=1 and E[Q_d²]=D/F, where F→1 exponentially and d=(I(α)+ε)M/log M. The Boolean polynomial sandwich is (1−S)Q_d² ≤ 1[S=0] ≤ Q_d². The lower and upper expectations both equal (1+o(1))D. For any interval, CRT transfer incurs absolute error exp((2I(α)+2ε+o(1))M) for either polynomial by the same degree and coefficient norm estimates. The main term has order length(I)D/Q. This proves the relative count when the exponent for length(I) exceeds α−b+2I(α), which tends to 6 log(3/2)−b as α decreases to 2. Both bounds concern the subfamily passing the named alignment, not the exact count over all A. No prime adjacency is inferred.
