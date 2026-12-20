# Half-power interpolation gives the global nonmonomial bank bound

The [local rectangle duality bound](https://github.com/eliottcassidy2000/math/blob/b664ab06c1d27cc381c90586546d1a23257be148/research/lagrange-bsd-cancellation-rectangle-duality-bound.md) did not count degree-capped global banks if the original form is too short to interpolate the full jet rectangle. The gap can be closed for the separate marker: interpolate on the two **half-powers**, not on the original form.

Let q be prime, h≥1, H_h=Z_q[U,V]_h and L⊂H_h a finite-index Z_q-lattice. Write D=q+1 and let Φ be the binary Frobenius form of degree D; its D distinct roots over the residue field lift to disjoint sections over Z_q. Let i=floor(K/2), j=ceil(K/2), K≥2, and suppose
```
   i h ≥ D Y−1.
```
If every mixed K-fold product of elements of L lies in (q^X, Φ^Y) in degree Kh, then
```
   length(H_h/L) ≥ DXY/(i²+j²).
```
If only every actual K-th power passes, replace X on the right by max(0,X−v_q(K!)). There is no monomial, separability-of-the-bank, or termwise assumption.

**Proof.** Write L_m for the span of all m-fold products, in H_mh. In the univariate chart dehomogenize by V=1 and filter by degree r. Let q^{a_r} be the index of the allowed leading coefficients in filtration degree r of L. Triangular elimination gives length(H_h/L)=Σ a_r. For each exponent m r+s with 0≤s<m, a product of m−s leading pivots at r and s leading pivots at r+1 realizes that leading exponent at q-order (m−s)a_r+s a_{r+1}; the final exponent mh costs m a_h. Even if other products cancel or improve the pivot, the index satisfies
```
length(H_mh/L_m) ≤ m² Σ a_r − m(m−1)(a_0+a_h)/2
                ≤ m² length(H_h/L).
```
Hermite restriction onto the D jet strips of order Y modulo q^X is surjective in both degrees ih and jh, by the restriction sequence on the projective line with divisor Y·div(Φ), since H¹(O(d−DY))=0 for d≥DY−1. Choose the same local line-bundle frames on both source shores so that multiplication is compatible with their tensor product. At each section pair opposite jet coefficients as in the local proof. The images of L_i and L_j are orthogonal in the direct sum of these perfect pairings: any product comes from L_K and vanishes at all D strips. The strips have total length DXY, so the ambient indices of L_i and L_j sum to at least DXY. Combine the upper bounds. For actual powers, polarize, then use the same proof with the shortened modulus. No interpolation hypothesis at degree h occurs.

**Manuscript regime.** Using the notation of the [weighted block analysis](https://github.com/eliottcassidy2000/math/blob/6cfec88b19e90b4666a675db5cace43661aa22f4/research/euclid-bsd-weighted-frobenius-staircase-budget.md), the local test has X≈ρN, Y≈γN, γ=n/20, while the power of the binary form is K≈ℓN/(2h) for ℓ shortenings and formal scale N. The half-power interpolation condition asymptotically asks ℓ/4>Dγ. At the optimized block ℓ≈8γD/0.98 this holds with a strict margin. The mixed-product lower bound is asymptotically D·2XY/K², exactly the leading weighted staircase cost. For a certificate requiring only actual powers the possible relative precision loss is at most ℓ/[2hρ(q−1)] to leading order; it tends to zero as h grows with a fixed selected prime set. This matches the manuscript's order of limits for the separate-marker coefficient budget. The result bounds finite-index banks whose **every** form passes; it cannot exclude a cheaper bank plus a further nonlinear selection of good forms, the fused trapezoid, or a different arithmetic point-transfer mechanism.

The useful archival translation is from an [earlier multiplication staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md): here each synthesized leading index between two neighboring base cells uses exactly those two pivots. One first multiplies the banks to make the missing readout available, then uses complementary-cell duality in that larger state.
