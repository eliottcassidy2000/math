# Exact counting fluctuations for the restored five-color widths

The [shared Pascal/Takagi slope](https://github.com/eliottcassidy2000/abstract-structures/blob/f8a89e323b5d5f208771d0967029c59a2a877ea2/abstract-concepts/pascal-mask-takagi-slope-and-five-color-widths.md) writes the restored widths as k_j=16j+13−2 popcount(j), j≥0. Choosing a width uniformly is different from choosing a gap uniformly: longer gaps contain more possible widths. The exact law below accounts for that length bias. It concerns the allowable widths of the pinned-wall model, not a random model for actual primes.

Put W=2^K and let X be uniform over the integers in [k_0,k_W), a range of length L=16W−2. Let J=max{j:k_j≤X} and define the scaled counting discrepancy D=16J−X+13. Then
```
min D = −13,       max D = 2K,
E D = K − 15/2 + (14+2K)/(16·2^K−2),
Var D = K + 85/4 + O(K³ 2^(−K)).
```
After centering at its expectation and scaling by √K, D converges to a standard normal. Thus the upper envelope is logarithmic, but the typical fluctuation about the growing center is only the square root of that logarithm.

## Exact finite mixture

Let j have ℓ trailing 1-bits. Its gap length is g_ℓ=14+2ℓ. Conditional on J=j, the offset U=X−k_j is uniform on 0,…,g_ℓ−1, and
```
D = 2 popcount(j) − U.
```
For ℓ<K the number of such j is 2^(K−ℓ−1), so the probability of that class is exactly 2^(K−ℓ−1)g_ℓ/L. Within it the free upper bits are independent fair bits, and are independent of U. Equivalently
```
D = 2ℓ + 2 Binomial(K−ℓ−1,1/2) − Uniform{0,…,13+2ℓ}.
```
The all-ones word contributes the remaining probability g_K/L with D=2K−U. The mixture is exact and supplies the whole law without a normal approximation.

In each ordinary class the conditional mean is K−15/2, independent of the number of trailing 1s; the exceptional word has mean one higher. The ordinary conditional variance is K−ℓ−1+(g_ℓ²−1)/12. In the limiting class distribution π_ℓ=g_ℓ/(16·2^(ℓ+1)), the first two moments of ℓ are 5/4 and 17/4, by geometric sums. Taking the mean of those variances gives the displayed constant 85/4. The discarded geometric tail and exceptional word contribute O(K³2^(−K)), including the between-class correction. The exact minimum follows from popcount(j)≥ℓ; the maximum comes from the all-ones word with offset zero. Finally ℓ and U are tight, and conditioning on any fixed ℓ leaves the fair binomial central limit theorem. Truncating the exponentially decaying class mixture therefore gives the asserted normal limit.

This is the same length-bias issue as the [shifted Jacobsthal wheel law](https://github.com/eliottcassidy2000/math/blob/078748442d1660ef67c1e5ded4dc0a0d58f488a5/research/ramanujan_jacobsthal_random_offsets_exact_radius_law_20261215.md): a uniformly sampled address weights each gap by its length. There the quantity read is distance to a safe coefficient; here it is the actual restored-width count. The direct [near-dyadic color census](https://github.com/eliottcassidy2000/math/blob/c48b97f1d8e0490c9e4b2621dc4bb32beb2c0d6f/research/gilbreath_wide_band_restored_color_width_spectrum_and_prime_screen_20261215.md) remains a separate test of prime residues. No distribution of actual prime overflows is inferred.

### Finite check

```js
for(let K=1;K<=12;K++){
  const W=2**K, L=16*W-2;
  let sum=0,lo=Infinity,hi=-Infinity;
  for(let j=0;j<W;j++){
    let s=0,t=0;for(let x=j;x;x>>=1)s+=x&1;
    for(let x=j;x&1;x>>=1)t++;
    for(let u=0;u<14+2*t;u++){
      let d=2*s-u;sum+=d;lo=Math.min(lo,d);hi=Math.max(hi,d);
    }
  }
  if(2*sum!==(2*K-15)*L+2*(14+2*K)||lo!==-13||hi!==2*K)throw Error("law");
}
```
