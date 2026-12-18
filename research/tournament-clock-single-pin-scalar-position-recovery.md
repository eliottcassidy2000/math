# A single pinned bond can be located without a new cost probe

The [finite-jet observation theorem](https://github.com/eliottcassidy2000/math/blob/e557de32aec550d8fdb176d05e0202e635e03dc1/research/tournament-clock-budget-poles-recovery-from-finite-jet.md) does not in general recover physical labels. For exactly one pinned bond and known positive physical cost coefficients, its scalar phase formula already recovers the pin speed and label under a simple noncollision condition. No endpoint needs to be free.

Let A be the known n-bond tridiagonal matrix with diagonal d=r+l and off-diagonal −τ=−sqrt(rl). If bond j is pinned at speed s, then the sole positive pole parameter is

    ρ = (A^(-1))_(jj) / s,

and the scalar phase formula evaluated at λ=0 after algebraic continuation has value B_sat=c_j s. Indeed the perturbation matrix is s^(-1)e_j e_jᵀ, so its conjugate by A^(-1/2) has rank one and this eigenvalue. It is visible to the baseline positive source supported on the free bonds, since their Green entries to j are all positive. There must be at least one free bond in the phase.

Multiplying the two measured quantities gives ρ B_sat = c_j (A^(-1))_(jj). If these known numbers are pairwise distinct, the pin site is unique, and then s=B_sat/c_j. This condition holds for generic known positive costs, since each collision excludes a single linear relation between two cost entries. It reads physical labels without a perturbation experiment.

For uniform costs the scalar law recovers the distance of the pin from the nearer end, with precisely the unavoidable reflection ambiguity (unless the pin sits at the center). To see this explicitly, set cosh θ=d/(2τ) with θ≥0. The diagonal Green entries for θ>0 are

    G_jj = sinh(jθ) sinh((n+1−j)θ) /
           [τ sinh θ sinh((n+1)θ)].

For θ=0 the quotient is j(n+1−j)/[τ(n+1)]. These formulas follow by solving the homogeneous second-order difference recurrence on either side of j with zero boundary values and matching the unit source there. By the product-to-sum formula for the hyperbolic sines, each entry depends strictly monotonically on closeness to the midpoint (the numerator is half the difference of cosh((n+1)θ) and cosh((n+1−2j)θ)). Thus equal values occur only at reflected labels. Conversely reflection of a single pin when costs are uniform simply conjugates the phase operator and source by the reversal permutation, leaving the entire scalar read unchanged. If box bounds are also known and rule out one position at the recovered speed, this last ambiguity can disappear.

This is a single-pin inverse theorem, not a replacement for the endpoint or polarized probes when multiple pins interact.
