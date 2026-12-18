# A finite budget jet recovers the visible pinned-bond poles

On a fixed linear-cost phase use the [inverse-budget pole expansion](https://github.com/eliottcassidy2000/math/blob/a7d7adb006173f345a76107b14901b40c879c7f2/research/tournament-common-bias-budget-stieltjes-phases-third-derivative.md). Knowing the inverse budget value at one interior gap and its first 2d+1 derivatives determines the entire phase's rational formula, when at most d bonds are pinned. No knowledge of which bonds are pinned is needed for this reconstruction. It does *not* recover the physical pin labels in general, nor does it predict the next phase transition.

## Mark the phase, then reconstruct

Write the phase formula as B(λ)=B_sat+Σ w_a λ/(1−ρ_a λ), with nonnegative weights and poles as in the linked note. At an interior λ₀ define
     
    m_n=B^(n+1)(λ₀)/(n+1)! = Σ v_a t_a^n,
    v_a=w_a/(1−ρ_a λ₀)^2,    t_a=ρ_a/(1−ρ_a λ₀).

Combine coincident atoms and discard zero weights. There are at most d positive atoms since the pole matrix has rank at most the number of pinned bonds. Zero is a possible further atom, but multiplying the measure by t removes it. Thus m_1,…,m_(2d) are the first 2d ordinary moments of a positive measure with at most d distinct atoms, namely the positive t_a with weights v_a t_a.

The size-d Hankel matrix (m_(i+j+1)) for 0≤i,j<d has rank r equal to the number of positive atoms: it is a Vandermonde Gram matrix with strictly positive weights. If r>0 its leading r-square minor is invertible. Solve
     
    Σ_(j=0)^(r−1) c_j m_(i+j+1) = −m_(i+r+1),  0≤i<r.

This produces the monic polynomial t^r+Σ c_j t^j whose roots are exactly the positive atom locations: integrating that polynomial against each of the first r monomials gives zero, and the r-square Vandermonde isolates each atom. The first r moments then recover the corresponding weights by Vandermonde inversion. Divide by the locations to recover each v_a, and subtract their sum from m_0 to recover the zero atom. If the matrix has rank zero there are no positive poles, and the phase is affine. The reconstruction actually uses derivatives only through order 2d+1, and only through order 2r+1 if the number of visible positive poles r is known.

Recover original ρ_a=t_a/(1+λ₀t_a) and w_a=v_a/(1+λ₀t_a)^2, and use B(λ₀) to fix the additive offset. In particular all higher local derivatives follow from this finite jet. The same data can be read from the gap as a function of budget: its first derivative is positive, so formal inverse series recover the needed inverse-budget coefficients to the same order.

## The integer-test analogy

Hankel positive definiteness is a global compatibility test, unlike checking one derivative sign at a time. The first 2-by-2 determinant for the **unshifted** moments is the ordinary weighted variance of the transformed poles; the inverse third derivative in the earlier note sees precisely the difference between the square of their mean and that variance. Higher Hankel ranks count the visible curvature directions; a pinned mode orthogonal to the marked free-site forcing has zero weight and is genuinely absent from every read. This is an observation theorem for the fixed phase, not a claim that raw speed labels or global Steiner placements can be recovered from budget data.
