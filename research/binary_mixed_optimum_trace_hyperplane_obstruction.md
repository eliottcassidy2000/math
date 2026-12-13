# A trace obstruction to binary mixed optimum covers, and a census-free rank-seven proof

Use the [odd-rank seam quantization](odd_optimal_frobenius_cover_quantized_seam.md). Over F2 in odd rank 2s+1, s≥2, the only possible mixed optimum has L=2^(s−1) additional large spaces, and 2^s small ones. Choose a largest subspace U, shared line ℓ≤U, and a complement X. Large spaces other than U project to linear graphs from X to U/ℓ, both of dimension s. For every x≠0, the L large projected values are distinct, and each other projected value is taken exactly twice by the small spaces (once for each lift mod ℓ).

## Zero sum and a field-chart obstruction

For every x≠0, add all the projected values in U/ℓ. The small entries cancel in pairs, and the sum of all vectors is zero since s≥2. Hence the sum of the L large graph maps is the zero map. In rank five this alone proves impossibility: there would be two large maps with zero sum, hence equal, contrary to disjointness off U.

Suppose now the large projected maps can be put, by linear coordinates and a common shear, in the form x↦a x for a running over an affine hyperplane D of K=F_(2^s), with X and U/ℓ both identified with K. **No mixed optimum can have this form, for any s≥2.**

Indeed let C be a small projected map. For every x≠0, C(x)/x must be outside D. Write D={a:Tr(βa)=ν} for β≠0, so Tr(βC(x)/x)=ν+1 on K×. Every binary-linear C has a unique expansion Σ_(j=0)^(s−1) c_j x^(2^j): there are 2^(s²) coefficient vectors, and two giving the same function would differ by a polynomial of degree at most 2^(s−1) vanishing throughout K. In the trace expression, each term j>0 contributes the exponents
```
(2^j−1)·2^i mod (2^s−1),   i=0,...,s−1.
```
These are cyclic rotations of a proper block of j ones. The orbit has length s and different j give disjoint orbits (their binary weights differ). Since monomials of degrees 0 through 2^s−2 are independent as functions on K×, constancy forces c_j=0 for every j>0. Thus every small projection must itself be scalar multiplication by a slope outside D. For a given x≠0 and residual slope, the two small lifts must therefore have identical projection. Their difference is a functional from X to ℓ; it has a nonzero kernel when s≥2. Those two small spaces then meet outside U, contradiction. This is a necessary obstruction to the standard multiplication-type realization, not a classification of all higher-rank models.

## Rank seven with no exhaustive search

For s=3 there are four large projected maps. Shear and change bases so two of them are 0 and I. The other two are A and B. The zero-sum law gives B=A+I. Both A and A+I are invertible, so the characteristic polynomial of A is an irreducible cubic over F2: it has no linear factor. Thus F2[A] is a copy of F8 acting by multiplication on the three-dimensional X. The four maps 0,I,A,A+I form exactly a hyperplane of that field chart. The preceding obstruction finishes the proof. This gives a conceptual proof of the [rank-seven exact-cover census](odd_optimal_frobenius_cover_quantized_seam.md#binary-rank-seven-also-has-no-intermediate-seam-finite-exact-check), not a claim of impossibility for non-field charts at arbitrary ranks.

The incidence shadow explains why this is stronger than checking a degree count: the small rows can form the right complete pair-label graph only if their *two functional lifts* stay distinct at every incident direction. The trace argument forces the labels into a scalar form for which this cannot happen.
