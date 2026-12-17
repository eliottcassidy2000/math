# Exact phase densities for every irrational blank transition

The [shared-offset critical quadratic](https://github.com/eliottcassidy2000/math/blob/602a50063b90b8c4e9e892f6325d6d532c758c29/research/heraclitus-artin-weak-common-mode-blank-threshold.md) gives infinitely many opposite first-blank outcomes for the two regressors √x and x√x. In fact, **every** critical transition has an exact density, the same within every arithmetic progression, and each transition ramp is linear.

Use λ=(2+√3)/B+κ/B² for fixed real κ. Define
```
θ = 2+√3, r = 1/√3, q = κ(1+r)/(2θ²),
β = (9−3√3)/7, γ = (−45+54√3)/49, D = β(1−β).
```
If q≤0, eventually all optima have zero physical blanks. If q>0, put m=floor(q) and t=q−m. Only m and m+1 blanks can occur for sufficiently large B. The proportion taking m+1, with arbitrary choices at ties, is
```
clamp(1/2 + γ(2t−1)/(2D), 0, 1).
```
In particular, at κ=8 the frequency of exactly one blank is 0.3123649530… rather than one half. For the first ramp the two endpoints in κ are approximately 6.618048219 and 11.042205819. The finite estimators are exact integer-budget optima; only the frequency is asymptotic. The sites are continuous, not restricted to an arithmetic resonance grid.

## Proof

The cited localization and uniform expansion give, after minimizing over the interior site and integer signal quota, the phase-dependent comparison
```
E_z(τ) = dist(τ+βz, Z)^2 + γ(z−q)^2
```
up to an error O(1/B) in the critical coefficient, uniformly over phases and the bounded relevant nonnegative integer z. Here τ is minus {B/(1+r)} plus a constant depending on κ, obtained by absorbing into τ all z-independent terms in the shift of the first squared residual. This uses the exact optimized interior site, not the continuous optimum frozen before rounding.

Since γ>1/4, any z<m is worse than m by at least γ−1/4, comparing the quadratic term and bounding each squared distance by 1/4. Likewise z>m+1 is worse than m+1. For q≤0 every positive z is worse than zero by that same fixed gap. These gaps transfer to the exact optimization.

With τ uniform modulo one, the difference between the two phase squares is
```
G(v) = dist(v+β,Z)^2 − dist(v,Z)^2,    v=τ+βm.
```
Cut the circle at the two nearest-integer discontinuities of the signed residuals. On the two remaining arcs G is affine with slopes 2β and −2(1−β). Each arc traverses the same interval [−D,D] once, in opposite directions: the endpoints are G(1/2)=−D and G(1/2−β)=D. Thus its pushforward density on that interval is the constant 1/(2β)+1/[2(1−β)]=1/(2D). The higher blank quota wins exactly when G(v)<γ(2t−1). This proves the clamp formula for the limiting comparison.

The phase generator 1/(1+r)=(3−√3)/2 is irrational, and remains irrational after multiplication by any positive step of a progression; hence phases are equidistributed on every progression. The sign comparison can differ from the exact finite one only when G is within O(1/B) of the threshold. Such budgets have zero relative density: first bound by a fixed-width neighborhood, then send that width to zero, using the uniform law for G. This also handles clamp endpoints and any exact ties.

The useful generalization is model-independent within this two-quota calculation: for any critical phase comparison of this form with γ>1/4 and nonintegral β, substitute the fractional part of β. The result is not specific to √3. In the [gluing atlas language](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), retain the *same* phase for both rounded quotas: independent phases would give a different distribution of the loss difference.