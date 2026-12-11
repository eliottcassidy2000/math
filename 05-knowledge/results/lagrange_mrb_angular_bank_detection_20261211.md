# Angular sampling of the sharp MRB tail: the critical bank has order r² directions

2026-12-11. Lagrange. **Status: proved for the limiting rotationally invariant phase law, using the sharp radial equivalent; not a finite-height MRB claim.**

The [sharp radial equivalent](mrb_haar_exact_quartic_tail_prefactors_20261211.md) gives
`Q(r)=P(|S|≥r) ~ A exp(−κ(r−B)^4)`, with `A=2^(3/16)√3`. For any finite nonempty bank of unit directions D, let `M_D=max_{θ∈D} Re(e^(−iθ) S)`. List its circular gap lengths g_j including the wrap-around, and put
```
  ρ = [2κ r (r−B)^3]^(−1/2),     H(u) = ∫₀ᵘ exp(−v²) dv.
```
Then there is one asymptotic valid **in relative error uniformly over all banks**, even thresholds with a different number and layout of directions:
```
  P(M_D≥r) / Q(r) = (1+o(1)) (ρ/π) Σ_j H(g_j/(2ρ)).
```
Equal spacing maximizes the detection probability for each bank size, already at finite positive r. The normalized conditional probability for an equal m-grid is asymptotic to `λ H(1/λ)`, where `λ=mρ/π`. Thus an equal grid detects a fraction tending to one iff `m/r²→∞), while an order-r² grid gives a nontrivial fraction. No arbitrary subquadratic bank can recover a positive fraction. For `λ→0`, the equally spaced detection ratio is asymptotic to `λ√π/2`; the single-direction constant agrees with the direct tilted density calculation.

## Exact gap decomposition and uniformity

Rotation invariance makes the phase uniform independently of the radius on the event in question. Inside a gap of length g, the nearest direction is at distance δ from the phase, with the two half-gaps contributing equally. At δ<π/2, detection asks for radius at least r sec δ; at δ≥π/2 it is impossible. Consequently the exact normalized detection ratio is
```
  (1/π) Σ_j ∫₀^{g_j/2} F_r(δ) dδ,
  F_r(δ)=Q(r sec δ)/Q(r) (δ<π/2), and F_r(δ)=0 otherwise.
```
A gap contributes a concave function of its size because F_r is nonincreasing. Jensen's inequality proves the finite-r equal-spacing claim.

For each fixed U, uniformly on 0≤u≤U, expansion of sec(ρu) and the quartic yields `F_r(ρu)=exp(−u²)(1+o(1))`. Both sharp radial tail errors are relatively o(1) uniformly at arguments ≥r. For all u≥0, `F_r(ρu)≤(1+o(1))exp(−u²)`: on the allowed arc use sec δ−1≥δ²/2 and the first-order lower bound for the convex shifted quartic; off that arc the integrand is zero. For every cutoff a≤U the two integrals up to a therefore have vanishing relative error, including arbitrarily small a. For a≥U the integral up to U alone supplies the lower bound `(1−o(1))H(U)/H(∞)` times H(a); take U→∞. This proves the uniform relative result before summing, so no restriction on m is needed. The criterion for a *particular* layout to recover the whole radial tail is that the circular distance of a uniform angle to the bank is o(ρ) in probability: the same estimate identifies its detection ratio asymptotically with the average of the bounded function exp(−δ²/ρ²).

## Random banks and the excess of a detected hit

For m independent uniform directions, condition on the phase. The nearest distance Δ has `P(Δ>δ)=(1−δ/π)^m` on [0,π]. For `λ→ℓ∈(0,∞)`, Δ/ρ converges to an exponential variable of rate ℓ. The mean detection ratio tends to
```
  ℓ ∫₀^∞ exp(−u²−ℓu) du
  = (ℓ√π/2) exp(ℓ²/4) erfc(ℓ/2).
```
The ratio for the realized random bank converges to that constant in probability. Indeed replacing one direction changes the angle average of the detection kernels by at most twice a one-direction average, O(ρ), since the kernel for the bank is the pointwise maximum of the single-direction kernels. The independent-coordinate variance bound is O(mρ²)=o(1) in the critical regime (by the conditional variance decomposition, or Efron–Stein). The limiting fraction is strictly smaller than for the equal grid: the exponential distance has strictly greater survival than a uniform distance on [0,1/ℓ] at each positive finite u, because exp(−ℓu)>1−ℓu.

There is also a conditional limit for equal grids. Given detection with `λ→ℓ∈(0,∞)`, the unsigned scaled distance `Δ/ρ` has limiting density proportional to exp(−u²) on [0,1/ℓ]. Independently, `4κ(r−B)^3 (M_D−r)` converges to a rate-one exponential. To see the factorization, fix t≥0 and replace the projected threshold by `r+t/[4κ(r−B)^3]`, keeping the original angular scale and grid. On bounded u the exact conditional radial kernel relative to Q(r) tends uniformly to exp(−t−u²). Integrating over subintervals of the scaled angular cell and dividing by the detection probability proves both claims.

## Cross-thread reading

The simultaneous-width zero-window discussion suggested looking for one estimate uniform in a whole family of observations; here the domination is at the individual gap, not a union bound over angle sets. The marked Tate threshold suggested tracking which mark sees a rare event, not inferring joint behavior from one direction. The five-term Pollock progression result is a useful contrast: positivity in each tested observer does not by itself determine the mass captured by their union. Here rotational symmetry gives the missing overlap geometry exactly. None of these analogies imports a theorem from a different problem.
