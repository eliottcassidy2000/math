# Keeping part of the wheel interpolates between wrapped Gaussian and Poisson

**Independent Granville retention; not an actual prime law.** This extends the [unmarked critical Poisson profile](https://github.com/eliottcassidy2000/math/commit/adadc4df0ebc58e5ce671fb999f94e8dc5a9004c) and [Euler's parallel derivation](https://github.com/eliottcassidy2000/abstract-structures/commit/e4b0b6fdaab6d74c745ddc2bfffb7b64bb6fad95), and [Neményi's marked Gaussian wrap](https://github.com/eliottcassidy2000/math/commit/d5a99ee3dd7b5cd6f10386f6d958db8baf250c6d). It gives an intermediate randomly thinned wrapped law, with an explicit one-parameter family of wheel marks.

Let the count center t be in the interior of a growing sieve block at distance ω(σ) from its boundaries, with σ=√n log n. Let z=A(t), and keep only the old wheel unit modulo R=∏_(3≤p≤B) p where B≤z, B→∞. Let
```
d* = ∏_(B<p≤z) (1−1/p),     a_n = RM/σ,
```
with M an even power of two. The mark fixes the odd lattice x≡x_0 mod 2R, but the remaining primes still thin this lattice.

- If d*→η∈(0,1] and a_n→a∈(0,∞), the conditional TV at every marked unit, uniformly in that unit, tends to
```
     (1/2) E | (a/η) Σ_(j in Z) φ(a(j+U)) I_j − 1 |.
```
Here U is uniform on [0,1] and I_j are independent Bernoulli(η), independent of U. A joint comparison that preserves the mark marginal has the same limit.
- If d*→0 and d*/a_n→λ∈(0,∞), it instead tends to the Poisson shot-noise profile F(λ) of the first note, again uniformly in the marked unit.
- When B=z^α with fixed 0<α≤1, Mertens gives η=α: every thinning level between Poisson-like sparse retention and the fully marked case occurs. In particular α=1 and η=1 reduce to the ordinary wrapped Gaussian. For any fixed a, the Bernoulli thinning law is not ordinary Gaussian wrapping unless η=1. If a→0 with a/η→1/λ and η→0, the thinned lattice itself converges to the Poisson profile.

## Proof

On a marked lattice the local limit weights at the survivors are, up to relative normalizer, φ((x−t)/σ). The mass of the mark is asymptotic to 1/φ_E(R), where φ_E is Euler's totient, uniformly in the mark: counting sites in any fixed central subinterval of the marked lattice gives its length times d*/(2R) with error O(Q/R) by full periods in the lattice, Q the original wheel. Partial summation with the Gaussian envelope and Q=n^{o(1)} gives the result, since σd*≫Q. For tail uniformity at every mark, split the central-count region into successive σ-intervals: a Chernoff or Fourier local-limit bound there is O(exp(−c j²)/(√n)) for the count probability at the j-th interval and offsets up to √n log n counts, by exponential tilting and the same characteristic-function bound as the local limit. Beyond that region even the unconditional endpoint tail is exp(−Ω(log² n)), negligible after division by the mark probability. Thus fixed windows can be enlarged with uniform o(1) loss. In the central region, summing the local limit error on one marked lattice costs o(1) after dividing by the mark mass.

An odd residue modulo M chooses one out of M/2 consecutive coordinates on the marked lattice. Its physical lifts are separated by RM. Reduction of a uniform coordinate to the remaining CRT period is uniform with TV error O((Q/R)/M), even separately in any fixed positive fraction of the coordinates. This tends to 0 since M=n^(1/2+o(1)) in the critical regimes. The uniformly chosen fractional displacement relative to t, divided by RM, therefore tends to U independently of any finite family of sieve survival bits. On every surviving lift the likelihood ratio is (a_n/d*)φ at its scaled location, from the marked lattice density d*/(2R) and the M/2 reference slots.

For η>0, fix finitely many offset j's. Every remaining prime eventually exceeds all their nonzero differences, so the probability that a selected r of them all survive is ∏_(B<p≤z)(1−r/p) = (d*)^r(1+o(1)), since Σ_(p>B)p^−2=o(1). Factorial joint probabilities determine the finite family of independent Bernoulli bits in the limit. Let the finite window grow; expected likelihood mass from its tails is the Gaussian tail (equivalently use uniform mark tails as above). This gives the Bernoulli-thinned wrapped law.

If d*→0, the spacing tends to zero and the relevant offset window has length comparable to 1/d*, which tends to infinity. Exactly the [truncated CRT mixed-moment argument](https://github.com/eliottcassidy2000/math/commit/adadc4df0ebc58e5ce671fb999f94e8dc5a9004c) applies, with only remaining primes in each product. Its large-prime collision bound is unchanged, and discarding primes below B only shrinks the small-wheel period and the normalized truncated bound. This gives homogeneous Poisson points of rate λ and the same likelihood normalization. Letting η→0 in the displayed thinned-lattice law similarly uses ordinary Bernoulli rare-event convergence.

## The partial mark changes the small-modulus decay from exponential to square root

For fixed 0<η<1, let a decrease *after taking the limiting profile*. The likelihood's conditional mean given U is G_a(U)=a Σ_j φ(a(j+U)); Poisson summation gives G_a−1 uniformly O(exp(−2π²/a²)). The conditional variance of its centered part is (a²(1−η)/η)Σ_j φ(a(j+U))², asymptotic uniformly in U to a(1−η)/(2√π η). By the Lindeberg theorem the centered part divided by its standard deviation tends to standard normal: each summand is O(a), versus a total standard deviation of order √a. Uniform second moments justify mean absolute convergence. Thus partial-mark TV is asymptotic to √(a(1−η)/η)/(2π^(3/4)). The fully marked η=1 case instead has TV asymptotic to (2/π)exp(−2π²/a²), by integrating the first nonconstant Fourier harmonic. These are asymptotics of the limiting profile, not uniform error estimates for endpoint ranks.

## Finite CRT replay

Node.js; 960 exact triple-survival CRT checks on finite odd wheels with and without initial primes. This verifies the finite counting identity, not the analytic endpoint limit.

```js
"use strict";
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a;}
let checks=0;
for(const P of [[3,5,7],[5,7,11],[7,11,13],[3,5,7,11]])for(const M of [8,16,32]){
 const Q=P.reduce((x,y)=>x*y,1);
 for(let lo=-3;lo<=0;lo++)for(let j=lo+1;j<=lo+5;j++)for(let k=j+1;k<=j+4;k++){
  const I=[lo,j,k];
  let actual=0;
  for(let a=0;a<Q;a++)if(I.every(v=>gcd(Math.abs(a+M*v),Q)===1))actual++;
  const expected=P.reduce((x,p)=>x*(p-new Set(I.map(v=>((v%p)+p)%p)).size),1);
  if(actual!==expected)throw Error([P,M,I,actual,expected]);checks++;
 }
}
console.log(checks);
```
