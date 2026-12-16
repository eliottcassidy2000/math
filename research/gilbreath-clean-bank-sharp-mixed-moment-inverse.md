# A sharp mixed inverse for finite clean wheel banks

The [divisor inverse](https://github.com/eliottcassidy2000/math/blob/ce81234215b601be35ac612dc51f7c93230192aa/research/heraclitus_gilbreath_tight_moment_bank_primitive_divisor_inverse.md) can exhaust tightly matched *integer* banks without knowing their product. Globally the [additive and CRT alias construction](https://github.com/eliottcassidy2000/math/blob/982cee165652d33f9cd19543c49535a47e2c9a3d/research/gilbreath-prime-bank-additive-and-crt-moment-alias.md) makes both kinds of read fail simultaneously for large banks. Here is the exact finite inverse **without** the raw product.

Let the bank size k be known and each eligible count a_i>m, with 1≤m≤k. Give the normalized survivals D(j)=∏_i(1−j/a_i) for j=1,…,m, and the additive power sums Σ_i a_i^h for h=1,…,k−m. These **k scalar reads** determine the unordered bank uniquely, even for real a_i. For k=m+1 in particular, the single additional read is just the sum of the eligible counts (equivalently the sum of the primes on a fixed clean chart). This separates the categorical triple aliases (14,16,78) and (12,26,40), whose sums are 108 and 78.

## Explicit reconstruction

Write Q(t)=∏_i(t−a_i), so Q(j)=Q(0)D(j), with D(0)=1. By Newton's identities, the additive reads fix precisely the coefficients of t^k down through t^m. Denote that known high-degree part by H. The remainder Q−H has degree <m. For any data vector on 0,…,m denote its top divided difference by
```
Λ(f) = (1/m!) Σ_(j=0)^m (−1)^(m−j) binom(m,j) f(j).
```
Then Q(0)Λ(D)=Λ(H). The denominator is nonzero: throughout [0,m], the m-th derivative of D has sign (−1)^m and is strictly nonzero. Differentiating the product gives a sum of terms, each with m factors (−1/a_i) and all undifferentiated factors positive. The m-th divided difference is an average of that derivative divided by m!, or directly an integral of the derivative over [0,1]^m divided by m!. Therefore
```
Q(0) = Λ(H)/Λ(D).
```
Interpolate Q−H from the values Q(0)D(j)−H(j). Their top divided difference vanishes, so this polynomial has degree <m. Finally recover the multiset of roots. All arithmetic up to the final factoring is exact for rational data, with no search on constituent prime size.

## Sharp for a real bank even with positive, distinct counts

For k>m, reduce the additive budget by one to k−m−1. Start with any distinct real counts >m and let I be the degree-at-most-m interpolant to Q on 0,…,m. Then Q_ε=Q+εI is monic with unchanged leading coefficients through t^(m+1), so the remaining additive reads are unchanged. At the sampled integers Q_ε(j)=(1+ε)Q(j), hence normalized reads are unchanged too. I(0)=Q(0)≠0, so the perturbation is nontrivial. For small ε real, all k distinct roots remain real and >m by preserving signs on disjoint isolating intervals. Thus dropping one additive read leaves a continuum in every simple real fiber. It does not follow that an integer or prime alternative exists.

The extra scalar restores scale, not a fresh sample point. Compare the archived [radial Cauchy transform](https://github.com/eliottcassidy2000/math/blob/88269eb0be980b117bd3b4016dec91b6c14377b3/01-canon/theorems/THM-1695-complex-radial-closed-and-the-charge-descent-path-to-gmc2.md), where recovery from a finite collection of moment-like reads is likewise different from knowing the full transform. This concerns CRT readout, not a prime-packet proof.
