# The many-wheel sieve box bound is sharp

For either the quadratic digit sieve or the parallel-twin sieve, let W_Y be the product of the model primes at most Y, and use the fully mixed order-r moment (remove separately each lag direction's stride-invariant part). Fix 2≤m≤r−1 and require m side lengths to be multiples of W_Y. Then the supremum of the absolute unnormalized lag-box sum has order
```
Y^(−ceil(m/2)) (log Y)^(−floor(m/2)).
```
All m long sides can have the very same length; all other sides have length one. If r−1>m, unit strides attain the lower bound. When every direction is long, a single fixed prime stride on all sides suffices. This proves sharpness of the [witness-partition upper bound](https://github.com/eliottcassidy2000/abstract-structures/blob/5851e1fb7fb5ceedd58237dcfb2e31a9e2f4ff25/abstract-concepts/sparse-sieve-corner-many-wheel-sides-witness-partition.md). For three sides the order is 1/(Y² log Y), for four it is 1/(Y² log² Y). The proof is about pointwise sieve forecasts, not actual prime correlations.

## Isolate pairs and one possible triple

Partition the long directions into pairs, except that when m is odd use one triple and pair all the rest. Give the different blocks disjoint dyadic bands of relevant primes, all at scale Y. Choose the common side length H by CRT: H≡0 mod W_Y and H≡floor(p/32) mod p for every prime in these bands. For each band impose a restriction by averaging the starting phases over the annihilator of the desired local frequency subspace. In a pair the retained subspace consists of (k,−k) on that pair with zero on every other lag; in a triple use (k,k,−2k), again with zero elsewhere. These restrictions are norm-one averages over finite groups. In concrete terms a pair is the diagonal-start projection of the [two-side lower bound](https://github.com/eliottcassidy2000/math/blob/b83b4b5d1bc51ffe672d9b21f97b49ae95a530fe/research/weil-sieve-corner-wheel-tail-sharp-diagonal-band.md), and a triple uses the kernel of the corresponding three-term linear functional.

Choose a fixed allowed prime ℓ>r below Y. If there are short sides, give them each local frequency 1 at ℓ and the long sides 0 there, by extracting that Fourier coefficient in the starting phases. Use unit strides. Otherwise extract frequency 1 on one long side alone at ℓ and use stride ℓ on all sides. In either case the anchor is locally nonzero at ℓ and all truly short lags are nonzero there. All primes outside the bands and ℓ are averaged out. The long-band frequencies sum to zero at each band prime, so they do not interfere with this anchor mark. Every lag in a chosen block needs the block frequency to be nonzero; if it is zero, the mixed projection kills the term, even for the long side with a fixed low-prime marker, since its stride kills that marker.

After projection the box sum factors exactly into the fixed positive coefficient at ℓ and one scalar factor per block. This uses the *disjointness* of the bands and the absence of other local frequencies, not statistical independence of actual lag data.

## A three-side block has the needed sign after moving its start

Write j=2 or 3 for the block size, β=(1,−1) or (1,1,−2), and D_H(u)=Σ_(n<H) exp(2π i n u). Its scalar factor is a sum over the nontrivial reduced rational phases η supported on that block's band. Its coefficient at η is
```
∏_(p in band) ∏_(i≤j) a_p(β_i η_p) · ∏_(i≤j) D_H(s β_i η),
```
where s is the common long stride and η_p is the local numerator. The starting phase factor is a single character in the combined block start, which can be chosen arbitrarily. At one prime p, use pigeonholing of 0,θ,…,8θ modulo one to choose 1≤u≤8 with ||uθ||≤1/8, where θ=d_p s^(-1)/p is interpreted using the inverse modulo p. Taking sk=u mod p then keeps all the local coefficients with β_i=1,−1,−2 bounded below by a constant times p^(-2). At the same time the length residue floor(p/32) makes each of the j geometric sums of magnitude ≫p, uniformly for large p, since the effective numerators have absolute values between 1 and 16. Thus the single-prime Fourier coefficient has magnitude ≫p^(-j).

The one-prime contribution as a function of the local start is real and has zero mean. Its maximum is at least half the absolute value of any one Fourier coefficient: its L¹ norm is twice its positive mass. Independently choose one maximizing start at each p. This choice aligns the singleton contributions even for the triple, where no absolute-square formula is available.

The remaining composite supports cannot cancel the singleton gain. For a support of distinct primes with product Q, the coefficient product without the D_H factors is at most ∏_(p|Q) C_j p^(-2j). Hölder on the reduced numerators gives
```
Σ_(a mod Q, gcd(a,Q)=1) ∏_(i≤j) |D_H(s β_i a/Q)| ≪_j Q^j.
```
In fact every sβ_i is invertible modulo Q, and each jth-power sum is O_j(Q^j) by reciprocals of distance to an integer. Consequently the total contribution from support sizes at least two is O_j((Σ_(p in band) p^(-j))²), little-oh of the aligned singleton total. Each block therefore contributes ≫_r Σ_(p in band) p^(-j), which is ≍_r Y^(1−j)/log Y by prime density in the relevant band.

Multiplying the pair contributions and, when present, the one triple proves the lower bound. The starting-phase supremum transfers to ordinary integer starts by the [continuous Fourier representation](https://github.com/eliottcassidy2000/math/blob/f7c9f68b8b373ce30872050ea3b3730d72dd3668/research/littlewood-sieve-lag-box-pointwise-wiener-coboundary.md) and CRT density. The companion upper bound gives the stated order; no optimal leading constant or bound at one short prescribed length follows.

The [single-spike comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/6e2387c05390d0ac5fd81786da54b2814d4cab5a/abstract-concepts/hardy-littlewood-moving-window-exact-single-spike.md) motivates isolating a contribution before taking absolute values, while the [individual-character mass calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/bd53b148e0bba340bd3646343037a5a09b553067/abstract-concepts/five-phase-sieve-largest-fourier-coefficient-mass.md) explains why unconditioned forecast mass does not itself bound these divided coefficients. Here the block denominator, not the separate unmarked frequencies, controls the composite-support error.

## Finite check of the single-prime triple choice

```js
for(const p of [67,71,73,79,83,89,97,101,103,109,113,127,131]){
 const H=Math.floor(p/32);
 for(let d=1;d<p;d++)for(let s=1;s<p;s++){
   let found=false;
   for(let k=1;k<p;k++){
     const u=s*k%p, v=d*k%p;
     if(u>8 || 8*Math.min(v,p-v)>p)continue;
     if(![u,2*u].every(a=>Math.abs(Math.sin(Math.PI*H*a/p))>0.04))continue;
     found=true;break;
   }
   if(!found)throw Error([p,d,s]);
 }
}
```
