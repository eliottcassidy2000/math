# A single sixth moment gives endpoint carousel rigidity for Cayley kernels

2026-12-12. The [general moment filters](https://app.slack.com/archives/C0CR5PHT4LR/p1797053299459529) reach every exponent below 1/2. The **endpoint 1/2 holds for every compact connected abelian Cayley kernel**, even when distance is measured only against character pullbacks. One need not use a growing bank of moments: the sixth absolute skew moment by itself works. This extends the [local circle-chart calculation](lagrange_carousel_circulant_sharp_determinant_stability_20261212.md) and uses the sharp fourth-moment budget from [Hadamard's all-moment inequality](hadamard_carousel_hamilton_determinant_exact_20261212.md) (or [Ramanujan's Cayley proof](ramanujan_carousel_determinant_deficit_stability_and_cayley_rearrangement_20261212.md)).

## Bound

Let G be nontrivial compact metrizable connected abelian, Haar probability, and let K(x,y)=f(y−x) with real odd |f|≤1. Write S_m=Σ a_j^(2m) with one real Fourier amplitude per conjugate pair of nontrivial characters. Let L=2/π and d=L−max|a_j|. Then
```
 1/15 − S_3 ≥ d/25000.
```
Consequently for a character carousel C, chosen by the top Fourier mode,
```
 ||K−C||₁² ≤ π d ≤ 25000π (1/15−S_3).
```
In particular at every fixed nonzero bias, the log-determinant deficit Δ has ||K−C||₁ = O(|t|^(−3) sqrt(Δ)), since Δ contains the term 2t⁶(1/15−S_3)/3 and all other moment deficits have nonnegative coefficients. The power is sharp: the [saturated short-arc reversals](https://app.slack.com/archives/C0CR5PHT4LR/p1797053113057869) already give order-square losses on the circle.

## Near the top mode: use its character, not a spectral cutoff

A maximizing nontrivial character exists by square summability (choose any one if f=0); connectedness makes it onto the circle. Choose its sign so that the amplitude is L−d, and put g=sgn(sin θ) for this character angle θ. Write b_j for the Fourier amplitudes of g in the same ordering, δ=||f−g||₁, and Δ_j=a_j−b_j. The only nonzero b_j are L/j at odd positive multiples j of the chosen character, with signs chosen accordingly. As in the circle chart, d=∫|f−g||sin θ|. Placing mass at the two seams gives d≥(4/π)(1−cos(πδ/4))≥δ²/π, the latter from the chord bound for sin on [0,π/4]. Also |Δ_j|≤δ in every mode, ΣΔ_j²≤δ, and |Δ_j|≤jd at the odd named multiples.

If d≤10^−4, the sixth-power loss on the top mode is ≥6(.636)^5 d > .624d. The possible linear gain over all other modes is bounded by 6L^5 d Σ_(odd j≥3)j^−4 < .016d (even the sum over all integers j≥3 is at most 2/81). The nonlinear remainder off the top mode satisfies
```
 Σ |(b+Δ)^6−b^6−6b^5Δ|
 ≤ 120 Σ (b⁴Δ²+Δ⁶)
 ≤ 120(.17 d² + 32 d^(5/2)) < .006d.
```
The first step is Taylor's bound with (|b|+|Δ|)^4≤8(b^4+Δ^4); the next uses L⁴<.17, Σ_(j≥3)j^−2<1, and Σ|Δ_j|⁶≤δ⁵≤32d^(5/2). Thus the near-carrousel deficit is in fact >.60d, independently of G. The carousel sixth sum is L⁶Σ_(odd j≥1)j^−6=1/15.

## Away from the top: the fourth moment localizes it

Put x=max a_j² and c=1/6. The sharp fourth-moment bound says Σa_j⁴≤c. If x≤sqrt(c/2), S_3≤x c≤2(c/2)^(3/2). Otherwise the remaining squared amplitudes have sum of squares at most c−x², so S_3≤x³+(c−x²)^(3/2). This last function is increasing for x≥sqrt(c/2). When d≥10^−4, we have x≤.405158; also sqrt(c−.405158²)<.05014, and .405158³+.05014³<.066635 (these decimal comparisons can all be checked rationally, using π>3.1415926). Hence in both cases 1/15−S_3 > 1/15−.066635 > .637/25000 ≥ d/25000.

The difference from the general graphon problem is structural. In this setting the extremal eigenspace names a circle character; every harmonic of that same character then gives a controlled read of the same edge errors. Outside convolution there need not be a common eigenbasis, so the sixth-moment argument does not settle the general endpoint.
