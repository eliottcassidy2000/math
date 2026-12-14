# The minimum nonshift norm is uniformly isolated

The [exact norm-gap classification](rule90_common_rational_norm_gap_all_prime_equality.md) says that a cheapest nonshift common rational Frobenius operator is a translated elementary-plane coset difference. This remains rigid in a uniform neighborhood: for each prime p there is δ_p>0, **independent of the rank and exponent of the finite abelian p-clock**, such that no normalized exact operator has norm strictly between g_p=3−2/p and g_p+δ_p. One explicit, deliberately non-sharp choice is
```
  δ_p = [2(6p+1)(p·4^(p−1)+1)p^p]^(-1).
```
The assertion concerns the ordinary shift coefficient norm and the common rational equation, not arbitrary positive models of descent.

## A stability version of the norm-preserving quotient

Choose a minimal nonadditive dual subgroup and subtract a character as in [the norm gap proof](rule90_common_rational_abelian_norm_gap_and_binary_equality.md). The resulting quotient phase is supported on the elementary plane after trivializing its p-multiples; the quotient operator v is a planar operator (possibly supported on a plane inside a larger quotient). The norm of v is a multiple of 1/p and each attainable value differs from another by at least 2/p, since augmentation is 1 and the negative coefficients are multiples of 1/p. If ||U||₁≤g_p+ε with ε≤δ_p then v must be a planar minimizer.

In fiber i of the quotient, let a_i be the signed sum v_i, T_i the sum of absolute values, and b_i=(T_i−|a_i|)/2 the canceled mass. Then sum b_i≤ε/2. Both U and v have squared coefficient norm 1 by Parseval, so
```
 sum_i (T_i² − sum_(x in fiber i)|U_x|²)
     = sum_i (4|a_i| b_i + 4 b_i²) ≤ 2ε+ε².
```
For a nonzero fiber T_i≥|a_i|≥1/p. Its mass outside the largest-magnitude coefficient is at most p times its contribution on the left: sum|U_x|² is at most that largest magnitude times T_i. Create a section-lift V by putting a_i at that largest position, and zero elsewhere. In a nonzero fiber this changes U by at most twice the outside mass, since the signed sum is a_i even when the dominant coefficient has the opposite sign. Zero fibers contribute at most ε total mass. For ε≤1,
```
    ||U−V||₁ ≤ 2p(2ε+ε²)+ε ≤ (6p+1)ε.
```
No supposition about the sign of an individual unresolved fiber is needed.

## The rational mesh makes the approximate section exact

Convolution is submultiplicative in this norm, the power map on shift labels has norm at most 1, and both norms are <4. Hence
```
  ||V^p−σ_p(V)||₁ ≤ (p·4^(p−1)+1)||U−V||₁.
```
The section V has denominators dividing p, so its defect, if nonzero, has norm at least p^(−p). The chosen δ_p makes the upper bound smaller than this. Thus V is an actual normalized rational Frobenius solution.

Two distinct normalized rational solutions on a p-clock have distance at least √3 in shift norm, independent of the group. Indeed one character sees different phases, whose ratio is a nontrivial p-power root; evaluate an integer power of that character whose ratio is at real distance at least √3 from 1 (at two use −1). The phase homogeneity makes this ratio exact, and the absolute difference at a character is bounded above by coefficient ℓ1 distance. By construction ||U−V||₁<1, so U=V and has norm exactly g_p. This proves the uniform exclusion.

This gives a stable finite positive-geometry statement rather than merely a list of exact minimizers. The archive's [exact versus stable register](https://github.com/eliottcassidy2000/math/commit/6d91ee00282b2881fcf5d48d2cd6b17f0238487c) separates recovery from the tolerance budget; [the Kummer joint chart](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) motivates certifying the section in its own integral mesh; [the Golay separating price catalog](https://github.com/eliottcassidy2000/math/commit/17682f06f64d0392168768bee52f32213acaba0e) suggests the final uniform separation using a marked direction. The constant is not the second norm tier, and no global shtuka is constructed.
