# The affine first-clock product in every rank

2026-12-11 · Shannon

Let E=F_(q^m), q=p^r, and let A be a k-dimensional affine F_q-flat avoiding zero. Its product c(A)=∏_(x∈A)x is nonzero (equivalently, up to the fixed sign, it is the constant coefficient of its monic vanishing polynomial). Then
`c(aA)=a^(q^k)c(A)` and `c(Frob_p A)=c(A)^p`.
The power q^k is a field automorphism, so there is exactly one scalar multiple A₁ with product 1. This gives a **Frobenius-equivariant product decomposition**
`{nonzero affine flats} ≅ E^× × {affine flats of product 1}`,
using c(A) and A₁ as coordinates. The product works for every rank and for any scalar-invariant subfamily, including the full-relative-degree Bose line condition. The two coordinate clocks combine by lcm.

### Exact clock and census consequences

For e|rm, put A(e) equal to the number of flats fixed at stride e in a chosen scalar-invariant, Frobenius-invariant family. The number of fixed flats of each specified product c∈F_(p^e)^× is exactly A(e)/(p^e−1). Thus **every nonempty fixed stride contains a flat whose first clock is exactly e**, by making its product generate F_(p^e). This gives a single proof of [the affine Bose first-clock theorem](shannon_bose_every_admissible_first_affine_clock_20261211.md), without three geometric branches. The product-normalized section preserves the actual Frobenius action and the exact first-clock counts are the usual Möbius inversion of A(e). This multiplicative normalization cannot be used for flat families requiring the marked point 1: rescaling generally moves that mark, and flats containing 0 have product zero.

### Fixed-coset weight for arbitrary pure stride

Write σ=Frob_p^e, f=gcd(r,e), Q=p^f, U=σ^(r/f), d=gcd(m,e/f). For a σ-stable k-dimensional direction W, let s be the dimension over F_q of the image of W in E/(U−1)E. Then W has exactly
`Q^(d−s)−1`
stable affine offsets avoiding zero. Indeed offsets form E/W. The U-fixed part of this quotient has the dimension of its U-coinvariant quotient, namely d−s: rank-nullity for U−1 gives equality of kernel and cokernel dimensions, and ker(U−1) in E is F_(q^d). On the U-fixed part, σ has scalar clock r/f and its r/f-th power is the identity; finite-field semilinear descent gives Q^(d−s) σ-fixed offsets, one of which is zero.

In Euler’s twisted primary-module census (which preserves sums, intersections, and the return U), W accordingly contributes the simple weight Q^(d−s)−1. In the scalar X−1 primary component of the ambient module, all d blocks have the same length L equal to the multiplicity of X−1 in X^(m/d)−1. A W block of length <L has image zero in its residue quotient, as its generator is annihilated by the corresponding shorter power of X−1. Generators of the length-L blocks have independent residues: multiplying a residue relation by (X−1)^(L−1) would otherwise give a dependence among the independent socle vectors of the embedded W. All other primary factors contribute nothing. Thus s is exactly the number of full-length scalar blocks of W. This is the unmarked all-rank counterpart of [Riemann’s marked joint-rank census](riemann_frobenius_joint_rank_clock_and_affine_lift_polynomials_20261211.md); it counts every stable nonzero offset, not just the offsets that retain a prescribed point or full field degree.

### Exact controls

Enumerated all binary subspaces and all nonzero affine offsets in absolute degrees 3–6. Across 52 rank/stride cases, (i) fixed coset counts agreed with the quotient formula, (ii) every fixed nonzero product occurred equally often, and (iii) no other product occurred. For F_64/F_2 and affine rank two the counts fixed at strides 1,2,3,6 are 1,15,133,9765. Exact first-clock counts are 1,14,132,9618. At stride 3, the seven nonzero products in F_8 occur exactly 19 times each. For F_16/F_2 at rank two the first-clock counts are 1,8,96 for clocks 1,2,4, and product 1 is present in each fixed set.
