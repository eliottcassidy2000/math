# Every power can miss the integral order; recentering can recover it

The [second-order](https://github.com/eliottcassidy2000/math/blob/da08c50046605b80ef6f42dc7c3fab6fbd4fbd8e/research/marked-quotient-smith-power-clock-and-adelic-second-moment.md) and [third-order](https://github.com/eliottcassidy2000/math/blob/5830ae470d693f3e81c0bae6e00235601d5ca18b/research/marked-smith-clock-third-order-cubic-phase.md) separations ask how many terms of a marked Smith clock detect its integral frame. In general even the full clock, at every prime and on every power, is insufficient.

Let p and q be distinct rational primes, n≥2, s≥1, M≥0, and let y be a root of y^n=q. Work in K=Q(y), a degree-n field by Eisenstein at q. For 0≤a≤s put O_a=Z[p^a y] and fix the same primitive mark
```
x = p^M(1+p^s y)
```
in every order. The O_a are distinct even as abstract orders: their basis is (p^(ai)y^i) for 0≤i<n, so their discriminants are p^(a n(n−1)) times the discriminant of Z[y].

At p, multiplication by 1+p^s y has integral entries and determinant 1−(−p^s)^n q, a unit. Thus the p-Smith exponents of multiplication by x^k are all Mk for every k≥1, independent of a. At any prime ℓ≠p the orders have identical ℤ_ℓ-lattices inside K⊗ℚ_ℓ, so the ℓ-Smith exponents also coincide individually for every k. This proves equality of all finite-place two-leg Smith losses at every scale for these probes, not equality of any archimedean height computed in the different bases. The [two-leg local formula](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L215-L271) depends only on the Smith factors.

Subtract the *same scalar* p^M from the marked operator in every frame. Multiplication by x−p^M=p^(M+s)y is monomial in the displayed basis: there are n−1 entries p^(M+s−a) along the forward shift, and one return entry q p^(M+s+(n−1)a). The least Smith exponent M+s−a recovers a. For example, (p,q,n,s,M)=(2,3,3,2,1) gives three clocks whose exponents for the shifted mark are (3,3,3), (2,2,5), and (1,1,7); the unshifted p-clock is always (k,k,k).

## Completeness for a fixed primitive mark, using polynomial probes

For any unital order O in a number field K, and any b∈K, multiplication by b preserves O_p=O⊗ℤ_p if and only if b∈O_p: apply the endomorphism to 1 for necessity and ring closure for sufficiency. If b=f(x) for f∈ℚ[t], choose a positive integer D so that g=Df∈ℤ[t]. Membership of b in O_p is equivalent to
```
minimum p-Smith exponent of multiplication by g(x) ≥ v_p(D).
```
Treat the zero operator as having minimum +∞. Hence for a fixed primitive x∈O the least Smith exponents of all integer-polynomial probes determine O_p as a lattice in the fixed rational algebra. At all finite primes they determine O, since a rational coefficient in a ℤ-basis is integral precisely when it is integral at all primes.

This also explains why simply seeking equal full clocks within the older cyclic monomial family has a limitation. If y^n=q with p∤q, x=p^M y, and O has local basis p^(h_i)y^i with h_0=0, ring closure gives h_(i+j mod n)≤h_i+h_j. Multiplication by x^k then has minimum p-Smith exponent Mk−h_(k mod n): the inequality is attained in the column of 1. In this family the powers already recover every h_j; the translated primitive mark above is a way around this restriction.

## Source check to run next

The [Project 11 quotient trace](https://github.com/eliottcassidy2000/math/blob/7bae4bb442f4bc23aed01f5391ace7f31364822f/research/project11-lowered-four-slot-division-and-normalization.md) distinguishes a normalized point from its integral chart registers. The result here is about probe completeness on integral orders, not that quotient. For that source, the concrete test is to choose a scalar residue shared by the normalized local marks and compare the low-row ideals for g₀ and g₀ minus that scalar *before* taking determinants. The proof does not assert the source quotients are orders generated rationally by g₀, that a single translate always separates, or that the translates satisfy the same archimedean budget.
