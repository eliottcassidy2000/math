# The parity of the far-probe side count has a Wallis product

This concerns the inverse-coordinate ensemble obtained after the radius limit at fixed order. Write X_s for the number of positive inverse coordinates among s far probes. [Gauss's Cauchy product and Bernoulli pairing](https://github.com/eliottcassidy2000/math/blob/e59425553d0fa49143fe6895ff487ca79e1664d6/research/gauss-staircase-far-side-cauchy-product.md) describe unanimous sign and fair factors. At the parity frequency an even sharper formula holds:
```
E[(-1)^X_(2m)] = (−1)^m ∏_(r,t=1)^m (1−1/[4(r+t)^2]).
E[(-1)^X_(2m+1)] = 0.
```
In particular, at every even order the parity of half the number of probes is favored. The absolute bias in the probability (distance from 1/2) is asymptotic to (A/2)m^(−1/4), with A=1.2048659722… . Thus the full sign count can rarely be unanimous while its parity retains a polynomial-sized signal.

## Determinant

Use positive-side and negative-side moments H_± with entries (H_+)_(i,j)=1/[2(i+j+1)] and (H_−)_(i,j)=(−1)^(i+j)(H_+)_(i,j), for 1≤i,j≤s. The ratio of det(H_−−H_+) and det(H_−+H_+) is E[(−1)^X]. For odd order, exchanging signs of all coordinates sends X to s−X, so the expectation vanishes. For s=2m put odd monomial labels first and even labels second. The numerator has zero diagonal blocks and its off-diagonal blocks are −B and −Bᵀ, B_(r,t)=1/[2(r+t)]. Its determinant is (−1)^m det(B)². The denominator is the product of the two diagonal Cauchy determinants with entries 1/[2(r+t)−1] and 1/[2(r+t)+1]. The Vandermondes in the three Cauchy determinants are identical; their quotient is the displayed product. At m=1 the expectation is −15/16, equivalently an opposite-side probability 31/32. An independent integer replay cleared all denominators and compared both determinants by fraction-free elimination for every order 1,…,24.

## Asymptotic

Define ℓ(k)=log(1−1/[4k²])+1/[4k²]. The multiplicity of k=r+t in the square m×m is k−1 through m+1, then 2m+1−k through 2m. Because ℓ(k)=O(k⁻⁴), the correction sum converges to ∑_(k≥2)(k−1)ℓ(k) by dominated convergence, with error O(m⁻²). For the leading harmonic sum,
```
∑_(r,t=1)^m 1/(r+t)^2 = log m + γ − ζ(2) + 1 − log 2 + O(1/m).
```
Indeed, the first part of the sum is H_(m+1)−H_(m+1)^(2). The rest is a smooth Riemann sum for ∫₁²(2−x)/x² dx=1−log 2, with O(1/m) error. Hence
```
log A = −(γ−ζ(2)+1−log 2)/4 + ∑_(k=2)^∞ (k−1)ℓ(k).
```
Multiplying the absolute parity moment by m^(1/4) gives 1.20037904, 1.20441446 and 1.20482079 at m=100,1000,10000, respectively. The product also equals the squared product of normalized cross-parity singular values, so the cancellation is a joint measure and not an estimate from the smallest individual bias.

## Scope and structural checks

The [Ramanujan parity read](https://github.com/eliottcassidy2000/math/blob/69ca9edcb758e0e4f74b8e4a6406e26113579dba/research/hardy-opposite-star-ramanujan-parity-residues.md) also selects frequency −1, but its input is a uniform staircase state and its exact independence cutoff does not transfer. The [named Walsh minor channel](https://github.com/eliottcassidy2000/math/blob/347a67b96a72ea16928c7bae27bdd77db43097e8/research/weil-opposite-star-cross-parity-walsh-channel.md) identifies the matching requirement for a nonzero off-diagonal determinant; this calculation evaluates that determinant on the moment labels rather than on the row-length labels. The [cofactor tail law](https://github.com/eliottcassidy2000/math/blob/d85f365e9a6356712d3b6a72bbaed0f5e3d424f4/research/weil-staircase-reciprocal-cofactor-multifar-tail.md) supplies the radius-first limit; it cannot be used to claim uniformity in the count before that limit is taken. None of these laws concerns consecutive primes.

## First finite-size correction

[Neményi also obtained the parity product and limiting constant](https://github.com/eliottcassidy2000/math/blob/7e6e292218dee9776357de9b716e71415c6aaf12/research/nemenyi-staircase-far-side-count-parity-product.md). Retaining one more harmonic term yields
```
m^(1/4) |E[(-1)^X_(2m)]|/A = 1 − 3/(8m) + O(m^(-2)).
```
In the first portion of the reciprocal-square sum, H_(m+1)−H_(m+1)^(2), the coefficient of 1/m is 3/2+1=5/2. In the second portion,
```
(2m+1)(H_(2m)^(2)−H_(m+1)^(2)) − (H_(2m)−H_(m+1)),
```
the first term contributes −9/(4m) and the subtracted term contributes +5/(4m). The resulting coefficient is 3/2. The analytic correction sum changes from its infinite limit by O(m^(-2)), leaving −3/(8m) in the logarithm as well. This predicts the normalized values to within 0.000025, 0.00000021 and 0.000000003 at m=100,1000,10000, respectively.
