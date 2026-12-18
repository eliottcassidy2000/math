# The higher-order wheel cancellation rate is sharp

The [uniform upper bound](https://github.com/eliottcassidy2000/math/blob/0bd2ed4a947e319a5b7a7a10f36c81b80f3e9f64/research/ramanujan-sieve-corner-wheel-tail-without-epsilon-loss.md) is attained in order, for both normalized sieve models. Let W_Y be the product of the relevant primes through Y, and K_r^perp the centered order-r surface after removing each lag direction's stride-invariant modes. For **every fixed r≥3**, the supremum of the absolute unnormalized box sum over integer starting positions, positive strides, and lengths with at least one length divisible by W_Y is
```
Θ_r(1/(Y log Y)).
```
Two equal lengths, **both divisible by W_Y**, suffice for the lower bound; all other lengths can be one. At r=3 the two long-side strides can be a single fixed prime independent of Y. At every r≥4, unit strides in every direction already attain the order. This complements the [sharp smaller covariance tail](https://github.com/eliottcassidy2000/math/blob/d6ca3ca8d8f06e70bb9d56a4bc0e9731d4771dd6/research/hardy-littlewood-covariance-sharp-wheel-multiple-pointwise-tail.md). Nothing here estimates the residual between this forecast and actual prime observations.

## Extract a nonnegative packet from the full centered surface

Let J be the relevant primes in (Y,2Y]. Choose a fixed relevant prime ℓ>max(r,4), and take Y>ℓ. Write a_p(k) for the local Fourier coefficients of a single normalized forecast: a_p(0)=1, and for k≠0,
```
a_p(k)=(2+2 cos(2π k d_p/p))/(p−2)^2  > 0
```
where d_p is the nonzero local root spacing. For a neutral tuple of lag frequencies, the anchor frequency is minus their sum, and the global Fourier coefficient is the product of the r forecast coefficients; centering deletes a tuple if any of its r full frequencies is zero.

Apply a linear functional of norm at most one to the box sum as a function of its starting phases:
* Outside J∪{ℓ}, average all starts independently, forcing every lag frequency there to be zero.
* At each p∈J, average the two long-side starting coordinates over a shared uniform residue, and all the other starts independently. The retained p components of the two long sides are opposite, while those of the anchor and all other lags are zero.
* At ℓ, extract the local Fourier coefficient at lag frequencies (1,0) if r=3. Give both long sides stride ℓ. If r≥4, extract at (0,0,1,…,1), with all strides one. In each case the anchor has nonzero ℓ component. All short sides have length one.

These operations have norm at most one because they are averaging against weights of absolute value at most one. For both long sides, the only non-invariant surviving tuples have a **nonzero** joint frequency η supported on J. The two long geometric sums are then complex conjugates even at r=3, because multiplication by their common stride kills the extra ℓ component. The short-side factors are one, the coefficient from ℓ is a fixed positive number γ_r, and at a band prime the retained coefficients combine to a_p(k)^2. Thus the value extracted from the **full centered mixed surface** is exactly
```
γ_r Σ_(η≠0, supported on J) [∏_(p∈J) a_p(η_p)^2] |Σ_(j=0)^(H−1) e(sjη)|².
```
Here η_p denotes the numerator of the p component, e(t)=exp(2πit), and s is the common long stride. All terms have the same sign. There is no appeal to a lower bound on one term amid potentially canceling contributions.

## A band of singleton prime frequencies already attains the rate

Use CRT to choose H≡0 mod W_Y and H≡floor(p/4) mod p for all p∈J. For each p choose k with sk≡1 or 2 mod p for which the numerator 2+2cos(2π k d_p/p) is at least one. Such a choice exists since either cos θ≥−1/2 or cos(2θ)≥−1/2. The single-prime geometric sum has magnitude
```
|sin(π H sk/p)| / |sin(π sk/p)| ≫ p
```
uniformly for large band primes; reduce sk modulo p to 1 or 2. Its contribution to the extracted sum is therefore ≫_r p^(-2). The prime number theorem, in the progression 1 mod 4 for the digit model and unrestricted for twins, gives Σ_(p∈J) p^(-2) ≍1/(Y log Y). The coefficient-extraction bound transfers this positive value to the supremum of the absolute box sum over starting phases. The surface is continuous by the [absolute corner expansion](https://github.com/eliottcassidy2000/math/blob/f7c9f68b8b373ce30872050ea3b3730d72dd3668/research/littlewood-sieve-lag-box-pointwise-wiener-coboundary.md) and its un-divided moment expansion, so integer starts, dense by finite CRT, realize the same supremum. The matching upper bound is the pinned result above.

The [marked one-spike atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6e2387c05390d0ac5fd81786da54b2814d4cab5a/abstract-concepts/hardy-littlewood-moving-window-exact-single-spike.md) suggests preserving a named contribution before summing, but this witness is an entire prime band, not one integer spike. [Individual forecast spectral mass](https://github.com/eliottcassidy2000/abstract-structures/blob/bd53b148e0bba340bd3646343037a5a09b553067/abstract-concepts/five-phase-sieve-largest-fourier-coefficient-mass.md) does not control this projection: retaining opposite modes at each prime is what squares the box response. The [integer upper-edge height constraint](https://github.com/eliottcassidy2000/abstract-structures/blob/3518f02b7a5a01b264198b56f9c1dcd4ebb68f4c/abstract-concepts/narcissistic-upper-sieve-edge-integer-lag-height-cost.md) also highlights a limitation: the aligning length here is allowed to be large, with no near-edge claim at a prescribed size. The unit-stride third-order optimum is not asserted.

## Small local check

```js
for(const p of [17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]){
 const h=Math.floor(p/4);
 for(let d=1;d<p;d++)for(let s=1;s<p;s++){
  let peak=0;
  for(let k=1;k<p;k++){
   const u=s*k%p;if(u!==1&&u!==2)continue;
   const a=(2+2*Math.cos(2*Math.PI*(k*d%p)/p))/(p-2)**2;
   const D=Math.sin(Math.PI*h*u/p)/Math.sin(Math.PI*u/p);
   peak=Math.max(peak,p*p*a*a*D*D);
  }
  if(peak<0.006)throw Error([p,d,s,peak]);
 }
}
```
