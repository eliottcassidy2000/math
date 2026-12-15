# Anti-invariant lattice and hyperplane-marked gluing on the eight-plane residual surface

Let S be a general smooth residual (2,2,4) surface in the eight-plane net, τ its free sign involution, and H its hyperplane class. Write M=U^19⊕E₈(−1)^6. The [integral descent calculation](https://github.com/eliottcassidy2000/math/blob/d1ff9692381ea4256907ec267302640cf5456ffc/research/hodge-eight-plane-residual-full-invariant-lattice.md) identifies the fixed lattice with M(2), using the quotient intersection form. Here we determine the complementary lattice, the whole integral involution up to isometry, and the exact change in gluing when H is kept as a mark.

## Complement and the integral swap model

The full lattice L=H²(S,Z) is even unimodular: it is torsion-free by simple connectedness and universal coefficients, unimodular by duality, and even by Wu since K_S=2H. Its signature is (39,135), from b₂=174 and signature −96. The fixed lattice is primitive, so L⁻=(L⁺)^⊥ has signature (20,68) and the opposite discriminant pairing of M(2). Its discriminant group is (Z/2)^86, with parity invariant δ=0: every vector x/2 in the dual of the scaled even unimodular M has square x²_M/2 integral. The corresponding opposite finite quadratic form is in fact the same, since its values are integers modulo 2.

The candidate U⊕M(2) has exactly these invariants. By [Nikulin, Theorem 3.6.2](https://www.mathnet.ru/links/191fb6f15a99cc4197e0843dd35010cf/im1677_eng.pdf#page=42), it is isometric to L⁻. Moreover the full even unimodular overlattice glues the two discriminant groups by an anti-isometry. By Nikulin's Theorem 3.6.3, the isometries of the indefinite 2-elementary complement surject to its discriminant isometries, so we can rectify the gluing to the identity on M/2M. The unscaled U in the negative eigenspace has no discriminant.

For the two scaled M factors, the glued elements are pairs (x/2,y/2) with x,y in M and x≡y mod 2M. The map to ((x+y)/2,(x−y)/2) is an integral isometry onto the usual orthogonal sum M⊕M. In it the sign change on y interchanges the two coordinates. Thus the **integral involution** is, up to lattice isometry,

    (L,τ) ≅ (M⊕M, swap) ⊕ (U, −id).

In particular the orbit-sum map 1+τ is surjective onto L⁺, and ker(1+τ)/im(1−τ) ≅ (Z/2)^2, coming exactly from the anti-invariant U. This result does not say the boundary quartics alone generate all invariant orbit sums.

## The hyperplane cuts the gluing by one bit

Integral weak Lefschetz for the smooth complete intersection makes H₂(S,Z)→H₂(P⁵,Z) surjective, hence H is primitive. If H corresponds to (h,h,0) in the swap model, h is then primitive in M and h²=8. Since M is unimodular, the linear form h· on M surjects onto Z. By [Eichler's criterion, Lemma 3.3](https://archive.ymsc.tsinghua.edu.cn/pacm_download/21/878-JDG-88-1-A3-gritsenko.pdf#page=8), h can be moved to e+4f in one hyperbolic plane. The same change on both M factors keeps the involution. Consequently

    (H⊥)⁺ ≅ U(2)^18 ⊕ E₈(−2)^6 ⊕ 〈−16〉,
    (H⊥)⁻ ≅ U ⊕ U(2)^19 ⊕ E₈(−2)^6.

Explicitly the full H-primitive lattice in the swap model consists of (a,b,c) satisfying (a+b)·h=0. Modulo its fixed-plus-anti orthogonal sum, it maps injectively to M/2M by a+b mod 2M. Indeed if a+b is even, then a−b is also even, and the fixed and anti projections are integral. A residue r occurs precisely when r·h=0 mod 2: given any representative, adjust by twice a vector pairing to one with h. Therefore

    H⊥ / ((H⊥)⁺ ⊕ (H⊥)⁻) ≅ (Z/2)^85.

The unrestricted index is 2^86. Keeping the hyperplane removes exactly one bit of the lattice gluing. Check: the two polarized eigenlattice discriminant orders are 2^88 and 2^86, and the full polarized lattice has order 16 because H is primitive in L. The index equation gives 2^85.

## Where the boundary and periods sit

For the [four fixed boundary generators](https://github.com/eliottcassidy2000/math/blob/ad150a202c6bb5be38f0cb85f146a7a3f5e8aaa3/research/hodge-eight-plane-boundary-quartic-fiber-lattice.md), passing to the quotient halves the Gram. In the indicated order U₀,U₁,U₂,U₃ it becomes 2(J₃−I₃)⊕〈−4〉. Replacing U₂ by U₂−U₀−U₁ makes this descended boundary form U(2)⊕〈−4〉²; the marked hyperplane is U₀+U₁+U₂−U₃ and has descended square 8. This refers only to the generated boundary lattice and does not assert its saturation.

For the Hodge calculation, adjunction identifies canonical forms with the degree-two polynomials on S, with the extra sign of the ambient determinant. The two quadratic relations are invariant. The nine mixed XY monomials therefore give the invariant (2,0) sector, and the twelve pure XX/YY monomials modulo the two relations give the ten-dimensional anti-invariant (2,0) sector. The complete Hodge triples are (9,68,9) and (10,68,10), respectively; removing H changes only the first middle number. The displayed lattice isometries are not claimed as Hodge isometries with independently chosen periods. Neither the new gluing nor the boundary form gives the missing (3,1) correspondence on the fourfold.
