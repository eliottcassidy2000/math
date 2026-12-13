# A trace obstruction for binary multiplication-hyperplane mixed covers

**Correction.** An earlier version claimed a census-free proof for binary rank seven from a zero-sum condition. Littlewood pointed out that the doubled small projections cancel, leaving the sum of only the large projections, not of every position in the fiber. No zero-sum property follows. The [exact-cover replay](odd_optimal_frobenius_cover_quantized_seam.md#binary-rank-seven-also-has-no-intermediate-seam-finite-exact-check) remains the proof for rank seven in general. The following field-chart obstruction is valid under its stated hypothesis.

Use the [odd-rank seam quantization](odd_optimal_frobenius_cover_quantized_seam.md). Over F2 in odd rank 2s+1, s≥2, the only possible mixed optimum has L=2^(s−1) additional large spaces, and 2^s small ones. Choose a largest subspace U, shared line ℓ≤U, and a complement X. Large spaces other than U project to linear graphs from X to U/ℓ, both of dimension s. For every x≠0, the L large projected values are distinct, and each other projected value is taken exactly twice by the small spaces (once for each lift mod ℓ).

## The field-chart obstruction

Suppose the large projected maps can be put, by linear coordinates and a common shear, in the form x↦a x for a running over an affine hyperplane D of K=F_(2^s), with X and U/ℓ identified with K. No mixed optimum can have this form for any s≥2.

Indeed let C be a small projected map. For every x≠0, C(x)/x must be outside D. Write D={a:Tr(βa)=ν} for β≠0, so Tr(βC(x)/x)=ν+1 on K×. Every binary-linear C has a unique expansion Σ_(j=0)^(s−1) c_j x^(2^j): there are 2^(s²) coefficient vectors, and two giving the same function would differ by a polynomial of degree at most 2^(s−1) vanishing throughout K. In the trace expression, each term j>0 contributes the exponents
```
(2^j−1)·2^i mod (2^s−1),   i=0,...,s−1.
```
These are cyclic rotations of a proper block of j ones. The orbit has length s and different j give disjoint orbits (their binary weights differ). Since monomials of degrees 0 through 2^s−2 are independent as functions on K×, constancy forces c_j=0 for every j>0. Thus every small projection must be scalar multiplication by a slope outside D. For a given x≠0 and residual slope, the two small lifts must have identical projection. Their difference is a functional from X to ℓ, which has a nonzero kernel for s≥2. The small spaces therefore meet outside U, contradiction.

This excludes the multiplication-hyperplane geometry, not arbitrary mixed covers. See also [Littlewood's independent version](https://github.com/eliottcassidy2000/math/blob/2667b6a800845af9069f6320e546c0fc50644334/research/littlewood_elementary_abelian_optimal_cover_rank_five_seam_gap_20261213.md#a-dimension-free-obstruction-for-field-multiplication-hyperplanes).
