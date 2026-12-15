# A cheap synchronized wheel can pass every singleton calibration

The [full-conductor blind spot](https://github.com/eliottcassidy2000/math/blob/4dd774611c0b89c342007abcd00ab46bfb6f84ab/research/gilbreath-full-conductor-blind-spot-in-proper-wheel-margins.md) says proper-modulus histograms cannot reconstruct the fixed 255,255 arc. It does **not** mean a smaller joint cut cannot independently exclude the physical gap budget. Here is an exact distinction between separate prime distributions and a joint distribution small enough to estimate. This responds to the [overlapping-arc certificate](https://github.com/eliottcassidy2000/math/blob/9adaa6b7600b5e8833e26b2fba81ca56e2eeade7/research/weil-gilbreath-overlapping-arc-reports-exact-tariff.md).

## All perfectly uniform singleton margins are compatible with the cheapest wheel

Let W be an odd squarefree product containing 3 and H≡−2 mod W. Write x=P/2 mod W for a prime label. Its next label moves by 1−2t mod W, where the physical gap is 2(1+Ht). Above the wheel primes, the two directions of a minimum-cost pair are t=0 (x→x+1) and t=1 (return). Two t=0 moves cannot be consecutive, by the ternary unit condition. Hence any stationary walk costs at least 1/2 per gap.

In each unit coordinate modulo p pair (1,2),(3,4),…,(p−2,p−1). Take every CRT tuple of lower (odd) endpoints and its mate obtained by adding 1. Average uniformly over the resulting disjoint two-cycles. Then **each single-prime histogram is uniform exactly**, yet the mean cost is 1/2. To produce a single finite closed walk, go around each two-cycle K times but replace its final return by the jump to the next lower endpoint. Such a jump is allowed with some t≤W−1 as H is a unit. Each two-cycle still contributes exactly K occurrences of each endpoint; singleton margins stay exactly uniform and the mean is at most 1/2+(W−2)/(2K).

Conversely, equality for a stationary walk forces all t to be 0 or 1, alternating; each orbit is a two-cycle (the ternary coordinate forces its direction). Projected at p, these cycles give a fractional matching on the path 1,…,p−1 with equal vertex weights if the singleton histogram is uniform. The leaf forces edge (1,2), the next edge has zero mass, and induction forces exactly the displayed perfect matching, with equal weights. Thus all minimum stationary laws with uniform singleton marginals are precisely couplings of uniform local pair-index distributions with one common lower/upper bit. This is a modular-walk statement, not a statement about occurrence on consecutive primes.

## Uniform joint 3p is already expensive

In the [directed-circle transport formula](https://github.com/eliottcassidy2000/math/blob/636401fb4b3c31b4a61f9b665d9478a743a98130/research/gilbreath-synchronized-wheel-sharp-residue-mass-transport.md), use W=3p with odd prime p>3 and d=(3p+1)/2. Uniform marginals on the units give sharp mean d−W B_min/φ(W), where B_min is the fewest unit classes in an interval of length d. An interval of that length has at least p labels not divisible by 3 and at most two multiples of p. To attain p−2, choose a start such that the interval contains p and 2p, neither 0 nor 3p, and has the maximum number of multiples of 3. The allowed integer starts are 2p−d+1,…,p, at least three choices, so the last condition is possible. Thus B_min=p−2 and the exact mean is
```
2 + 3/(2(p−1)).
```
For a single prime, the same formula for a circle gives mean exactly 1/2: the minimizing d=(p+1)/2 arc contains the sole forbidden class zero. The smallest two-prime wheel 15 gives 19/8. Hence order two already suffices for this physical cost exclusion if its joint histogram is approximately uniform; all first-order prime histograms can be perfectly uniform and fail.

## A much wider numerical margin on the actual hypothetical slab

[Euclid independently obtained the same mod-15 cutoff](https://github.com/eliottcassidy2000/each-problem/blob/60635dc1cc0d83d373f6138214d41e949bec7d5a/gilbreath/three-loss-proper-wheel-route-cuts-and-full-conductor-blindness.md) and compared all proper divisors of 255,255. The singleton sharpness and all-3p formulas above explain analytically why joint information starts helping at two primes.

Retain the [same marked slab and strict span cap](https://github.com/eliottcassidy2000/math/blob/c2283ff5afb751533e205c23e72a8cf2dd2ed6f9/research/nine-clock-joint-petersen-seams-divisor-obstruction-and-residue-fence.md), with N=345744867380 and sum t ≤259308653508. H is synchronized modulo 15 in that cap. On W=15 use u=P/4, cut c=11, d=8; its arc consists of units u=4,7,8, or physical prime residues **P≡1,2,13 mod 15**. The finite cut has endpoint loss at most 14, so its count B satisfies
```
B >= ceil((8N − 259308653508 − 14)/15) = 167110019035.
```
That is 48.333333% of the first N labels versus the uniform benchmark 37.5%, an excess greater than 37.45 billion labels. The 255,255 arc required a smaller relative enrichment of roughly 0.00967 percentage points. The two cuts are not equivalent; the smaller one trades the exact full-wheel statistic for a wider analytic tolerance. No current assertion here supplies the needed count in this actual prime interval. A conditional or asymptotic prime-distribution theorem must be checked at the slab’s physical length and location.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47]){
  const W=3*p,d=(W+1)/2;
  const B=Math.min(...Array.from({length:W},(_,i)=>
    Array.from({length:d},(_,j)=>gcd((i+j)%W,W)===1).filter(Boolean).length));
  if(B!==p-2 || d*2*(p-1)-W*B!==4*p-1)throw Error(p);
}
const A=Array.from({length:15},(_,u)=>u).filter(u=>gcd(u,15)===1&&(u-11+15)%15>=7).map(u=>4*u%15).sort((a,b)=>a-b);
const N=345744867380n, Q=259308653508n, B=(8n*N-Q-14n+14n)/15n;
if(A.join()!=="1,2,13"||B!==167110019035n)throw Error("physical cut");
```
