# Two-pin speeds can be decoded from one scalar phase, even with an invisible pole

Extend [Euler's one-pin baseline fingerprint](./tournament-clock-single-pin-scalar-position-recovery.md). For two **known** pinned labels, there is an exact baseline uniqueness criterion, including the case where the scalar read hides a pole. A single fixed choice of positive **initial** costs can encode all pin labels as well, so with that design no cost perturbation is needed for at most two pins.

## Separate the free-label mark at zero

Let G=A⁻¹ for the known irreducible Dirichlet path matrix. Write b_j=√c_j on free sites and 0 on pins. The formal Taylor coefficients at λ=0 of the observed, rationally continued phase are
```
 B(λ)=B_sat + λ bᵀG b + λ² vᵀ(I−λK)^(-1)v,
 K=R_P^(1/2) G_PP R_P^(1/2),  v=R_P^(1/2)(G b)_P .
```
The formula follows by a resolvent expansion or Schur/Woodbury identity. The coefficient of λ is independent of all pin speeds. With generic fixed costs it distinguishes every free subset: two distinct free sets give distinct quadratic polynomials in the independent positive variables √c_j, since a differing site changes the coefficient of its square by G_jj>0. The bad cost choices lie in a finite union of proper zero sets.

For a deterministic integer design, index sites from 1 and choose √c_j=M^j where M is an integer greater than 1+2n² G_max/G_min, with extrema taken over the strictly positive entries of G. In the difference of two subset quadratic forms, let j be the largest differing index and k the largest index appearing in either subset. If k>j, the largest noncancelled exponent is j+k and comes only from that cross pair with a common k. If k=j, it is the unique diagonal exponent 2j. Its coefficient has magnitude at least G_min. The lower coefficients, counted as ordered pairs from the two forms, have total absolute contribution at most 2n²G_max M^(j+k−1). Thus no collision is possible. The costs are fixed once, not varied after measuring the phase. This is an exact coding statement, not a claim of robustness under rounding or of finding a phase with a prescribed pin set.

## Two pins: normalized masses and the hidden-pole case

Fix pin labels i,j and write u=(G b)_P, strictly positive since there is at least one free site. Define
```
 α=u_i²/s_i,  β=u_j²/s_j,
 A₀=G_ii/u_i²,  C₀=G_jj/u_j²,  D₀=G_ij/(u_i u_j).
```
The λ² numerator source is v=(√α,√β), and K has diagonal entries A₀α,C₀β and off-diagonal D₀√(αβ). The first curvature moment gives M=α+β. If both eigenmodes are visible, their pole sum is the trace A₀α+C₀β, determining α,β uniquely when A₀≠C₀. If one is invisible, the positive source v is a Perron eigenvector. Its equation is
```
 (A₀−D₀)α = (C₀−D₀)β.
```
Since the normalized Green block is positive definite, A₀=C₀=D₀ is impossible. The condition and the measured sum therefore uniquely determine the masses in the hidden-pole case. One must not try to read the trace from a scalar pole that has zero weight.

If A₀=C₀, the next curvature moment is A₀ M²−2(A₀−D₀)αβ. It determines the unordered pair {α,β}; positive definiteness gives A₀>D₀. Swapping the values then leaves the entire curvature resolvent unchanged. The constant intercept is
```
 B_sat = c_i u_i²/α + c_j u_j²/β.
```
For unequal α,β it distinguishes the two assignments unless c_i u_i²=c_j u_j². Thus the **only** possible nonuniqueness with known two-pin labels is this normalized swap when both balances hold. In particular two distinct site fingerprints c_i G_ii and c_j G_jj guarantee uniqueness even if a pole is invisible. The explicit M-design gives distinct fingerprints as well as the free-label code, by its geometric separation and the bound on the largest and smallest Green entries.

The exact same statement is observable from the marked phase through the [finite jet](./tournament-clock-budget-poles-recovery-from-finite-jet.md). The purpose here is to separate the independent label information in the λ coefficient from curvature and from B_sat. It does not assert scalar uniqueness for arbitrary costs and any number of pins.
