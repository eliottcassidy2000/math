# One endpoint cost probe recovers the labeled pins of a budget phase

[Euler's finite-jet theorem](./tournament-clock-budget-poles-recovery-from-finite-jet.md) recovers the scalar inverse-budget curve but need not recover its physical pin labels. On a strictly marked linear-cost phase that has a **free endpoint bond**, take the same read at two small opposite changes of that endpoint's cost square root. The centered second difference gives one endpoint Weyl function. This recovers **every pin label and speed**, even when free bonds separate the pins, and every positive endpoint pole is visible.

## The actual scalar measurement

Put n=m−1, A=tridiag(−b,d,−b), and R the diagonal matrix with R_j=1/s_j at each pin and zero on free bonds. On a fixed phase the inverse budget is
```
 B_b(λ) = B_sat + λ bᵀ(A−λR)^(-1)b,
 b_j = sqrt(c_j) on free bonds, zero on pins.
```
In this equation b as a vector is the source; the scalar off-diagonal magnitude b in A is fixed throughout (write τ for it below). Hold all pinned costs fixed. If the first bond is free, vary the first source entry to b_1±ε, with both choices positive. For ε small and λ in a sufficiently short interval around the marked point the active set remains fixed: the explicit phase solution and all free margins and strict clip inequalities vary continuously. Thus
```
 [B_(b+εe₁)(λ)+B_(b−εe₁)(λ)−2B_b(λ)]/(2ε² λ)
   = G_1(λ) := e₁ᵀ(A−λR)^(-1)e₁ .
```
No known value of B_sat is needed. The three phase curves may be obtained from finite jets by the earlier theorem. Equivalently, combine their jets into the endpoint quadratic response and apply the same moment reconstruction.

## Peel the path, including zero-mass cuts

For j=1,…,n let G_j be the first diagonal entry of the resolvent of the tail starting at j. By eliminating the remaining tail,
```
 G_j(λ)^(-1) = d−λ R_j−τ² G_(j+1)(λ),    G_(n+1)=0.
```
The single rational function G_1 therefore determines all R_j in their **physical order**. First read
```
 R_j = lim_(t→∞) [1/G_j(−t)]/t,
```
then recover G_(j+1) from the recurrence. For negative λ=−t the positive tail matrix is A_tail+tR_tail≥A_tail, so G_(j+1)(−t) is bounded by the corresponding diagonal entry of A_tail⁻¹. This proves the limit whether R_j is positive or zero; a free cut is not an ambiguity in the peel. Evaluation at negative λ is algebraic continuation of the recovered rational function, not a physical request to operate the clock at a negative gap.

Every positive atom of K=A^(-1/2)R A^(-1/2) is simple and has nonzero weight for A^(-1/2)e₁. For if Kv=ρv, ρ>0, then y=A^(-1/2)v solves A y=ρ⁻¹ R y. If its first coordinate vanished, the first tridiagonal row would force y₂=0 and then every coordinate to vanish. The same recurrence determines y from its first coordinate, proving simplicity. Consequently the shifted Hankel rank of this endpoint probe equals rank R, the **actual number of pins**, not merely a lower bound counting whatever the original source happened to see.

## What this adds to phase prediction

If the physical floors and caps are also known, the reconstructed R identifies which named constraints are active (a positive R_j gives the speed 1/R_j). At the baseline cost vector, the full height is x(λ)=λ(A−λR)^(-1)b. To predict the next upward transition, test each current floor for x_j=√c_j L_j and each free bond for x_j=√c_j U_j. Take the first reachable root along the phase and all ties. Monotonicity of the phase solution rules out an upward exit from a cap. This predicts the boundary of the observed phase, not the subsequent optimum without updating the active set. If there is no free endpoint or the mark is already at a switching tie, this probe is not asserted to resolve the labels.

An interior-only warning: with one free middle bond and two pinned ends, the single source at the middle sees inverse diagonal d−λR_middle−τ²/(d−λR_left)−τ²/(d−λR_right). Reflection exchanges the two end labels without changing that read. The endpoint condition is structural, not a convenience for choosing a basis.
