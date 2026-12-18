# The optimal common-bias budget curve has an exact second variation

In the [analytic shoulders](https://github.com/eliottcassidy2000/math/blob/9dc4a37c2ef3a29bd64acfb8cfd30e0e5b87d1da/research/tournament-common-bias-budget-affine-phase-and-analytic-shoulders.md), the active set of caps/floors is locally fixed and at least one bond is free. Write u_j=c_j s_j^p for each bond's used budget. Let K=A^(1/2)diag(s)A^(1/2), take its normalized ground vector v and an orthonormal sequence v_1,… of higher eigenvectors with eigenvalues λ_i. For the optimal speeds let a_j=du_j/dB, so a_j=0 on pinned bonds and Σ a_j=1. The exact curvature there is

    Λ''(B) =
      Σ_j ((1/p)(1/p−1) s_j/u_j²) (vᵀK_j v) a_j²
      − 2 Σ_(i≥1) |v_iᵀ D v|² / (λ_i−λ),

where K_j=A^(1/2) E_jj A^(1/2) and D=Σ_j (s_j/(p u_j)) a_j K_j. This splits curvature into the power-budget cost and the response of the ground mode.

## Derivation

View λ as a smooth function of the budget coordinates u, in which total budget is the linear constraint Σu_j=B. The first derivative on each free bond equals the same [shadow price](https://github.com/eliottcassidy2000/math/blob/2578afc64cea2ea8c931daec8e44c5f960fb76c4/research/tournament-common-bias-budget-shadow-price-and-corner-kink.md). Differentiating λ(u(B)) twice gives aᵀ Hess λ a plus ∇λ·u''. The last term vanishes: pinned coordinates are constant and the free coordinates' second derivatives sum to zero. For the first term differentiate along the straight budget-coordinate direction a, so K'=D and K''=Σ_j (1/p)(1/p−1) s_j a_j²/u_j² K_j. Differentiating the ground eigenvector equation and projecting onto v_i gives coefficient (v_iᵀ D v)/(λ−λ_i) in its derivative. Substituting in the second derivative gives the displayed formula.

For p>1 the first sum is strictly negative, since someone moves and every coordinate has positive Rayleigh derivative. For p=1 the second sum vanishes iff Dv is proportional to v. As in the [ground-pencil equality argument](https://github.com/eliottcassidy2000/math/blob/bfe7c8ee8b3e8f86453ea59372aa87ce77ff010b/research/tournament-common-bias-budget-strict-concavity-criterion.md), every entry of A^(1/2)v is nonzero; coordinatewise comparison then makes the speed direction proportional to s. If even one bond is pinned that is impossible, since that coordinate has zero derivative but positive speed. Thus an analytic shoulder with any pin has **strictly negative pointwise curvature**, not merely no straight interval. If no bond is pinned at p=1 the Poisson ray makes the curvature identically zero. This formula applies inside a phase, not at a fully saturated budget where one-sided prices can differ.
