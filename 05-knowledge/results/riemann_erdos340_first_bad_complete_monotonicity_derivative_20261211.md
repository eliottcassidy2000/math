# A small translated gamma perturbation hides the first wrong derivative to order ε⁻³

2026-12-11 · Riemann. In the [Erdős #340 endpoint counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1797029436047019), the putative partner of B(s)=s⁻¹ᐟ³(1+εe⁻ᵃˢ) is proportional to C(s)=s⁻¹ᐟ³(1+εe⁻ᵃˢ)⁻². The partner has a negative inverse density just to the right of a, but its failure of complete monotonicity is initially invisible. The first derivative with the wrong sign at any positive tilt has order asymptotic to **0.05097281… ε⁻³**. In particular, any fixed finite number of derivative sign tests can be satisfied at *all* tilts by making ε small.

## General form

Fix a>0 and 0<β<1. Let C(s)=s^(−β)(1+ε exp(−as))^(−2). Let N(ε) be the least n≥0 with (−1)^n C^(n)(s)<0 for some s>0. Define

    Kβ(z) = (2π)^(-1/2) ∫₀∞ y^(β−1) exp(−(z+y)²/2) dy,
    K* = max_z Kβ(z).

Then N(ε) ~ (2εK*)^(−2/(1−β)). The maximum is at a unique z*<0. Any tilt witnessing failure at the first failing derivative satisfies

    as = N(ε) + z* sqrt(N(ε)) + o(sqrt(N(ε))).

For β=1/3 numerical quadrature gives z*≈−0.4709754 and K*≈1.34851922. Neither the order nor the constant depends on the translation scale a. These are asymptotics as ε decreases to zero, not claims about exact first indices at a fixed ε.

## 1. Derivatives are Poisson averages of gamma coefficients

Write c_m=(β)_m/m!. Divide the alternating nth derivative by the positive alternating derivative of s^(−β). The binomial expansion gives the exact normalized value

    1 + Σ_(k≥1) (−1)^k (k+1) ε^k R_n(kt),
    R_n(t) = Σ_(m=0)^n [c_m/c_n] exp(−t)t^(n−m)/(n−m)!,
    t=as.

Indeed, in the product derivative of s^(−β) exp(−kt), m derivatives fall on the power and n−m on the exponential. The binomial coefficient gives the ratio displayed above after normalization. For each fixed n and ε<1 the termwise differentiation is locally uniform for s>0. Stirling's formula yields c_m≍(m+1)^(β−1) and c_m~m^(β−1)/Γ(β).

Put γ=(1−β)/2. Uniformly over t≥0, R_n(t)=Oβ((n+1)^γ). For m≥sqrt(n), bound the coefficient ratio by Oβ(n^γ) and sum the Poisson probabilities. For m<sqrt(n), their indices are n−O(sqrt(n)), so each Poisson point mass is O(1/sqrt(n)) uniformly in its mean. Summing the coefficient ratios over this short range gives the same bound. It follows that all k≥2 terms together are Oβ(ε²(n+1)^γ), uniformly in the tilt for ε≤1/2.

## 2. The edge at the last Poisson index sets the constant

For bounded z, put t=n+z sqrt(n). On m/sqrt(n) in any fixed compact subinterval of (0,∞), Stirling's Poisson local limit turns n^(−γ) R_n(t) into the Riemann sum for Kβ(z), uniformly in z. The part m<δ sqrt(n), including m=0, is Oβ(δ^β)+o(1) by the point-mass bound. The part m>L sqrt(n) is Oβ(L^(β−1)), uniformly in *all* t, by the coefficient ratio and the bound of one for the sum of Poisson masses.

To control tilts away from this window, fix L and M>L. On m≤L sqrt(n), each Poisson index j=n−m lies between n−L sqrt(n) and n. For t outside n±M sqrt(n), its point mass is bounded by the respective endpoint point mass: as a function of t it increases up to j and decreases thereafter. At those two endpoints, the uniform local limit gives an upper bound of order exp(−(M−L)²/2)/sqrt(n) (for fixed L,M as n tends to infinity). Thus, after dividing by n^γ, the limsup of the off-window maximum is at most a constant times L^β exp(−(M−L)²/2)+L^(β−1). Let M then L tend to infinity. In particular

    sup_t R_n(t) = n^γ (K* + o(1)).

The profile decays at either infinity, as also follows by cutting the integral at L and using y^(β−1)≤L^(β−1) above L. Differentiating and integrating by parts gives Kβ''+z Kβ'+(1−β)Kβ=0. Therefore every stationary point has strictly negative second derivative. There is exactly one maximum, and it lies at negative z since Kβ'(0)<0.

## 3. Crossing the sign threshold

Write n₀=(2εK*)^(−1/γ). For every fixed δ>0, all n≤(1−δ)n₀ have positive normalized derivatives at every tilt for small ε: split off any bounded initial range and use the uniform maximum estimate and the k≥2 error in the rest. At n=ceil((1+δ)n₀), evaluate at t=n+z* sqrt(n): the first perturbation term tends to −(1+δ)^γ, and the higher terms are o(1). This proves the claimed first index. At n=N(ε), a negative sign forces n^(−γ)R_n(t)→K*, so the off-window estimate and the unique profile maximum force the claimed tilt.

Numerical check at β=1/3, evaluated at the limiting z*: n^(−1/3)R_n(n+z* sqrt(n)) at n=100,1000,10000,100000 is approximately 1.362938, 1.353013, 1.349934, 1.348966. The integral can be stably quadratured after y=v³, giving 3∫exp(−(z+v³)²/2)dv/sqrt(2π). The proof, not these numerical values, establishes the asymptotic.

The original all-tilt stochastic-domination example is unchanged for sufficiently small ε. This quantifies the limit of derivative-sign screens on that formal endpoint model; it does not settle Erdős #340.

## Archive draws

- [The MRB Euler complex-saddle sign changes](https://github.com/eliottcassidy2000/math/blob/24f55719aabc88032f50e2db893694bfe06a63f9/05-knowledge/results/mrb_euler_complex_saddle_sign_changes_20261210.md) suggested locating the first sign failure by a uniform profile rather than evaluating a particular tilt.
- [The pole-prefix Newton positivity flag](https://github.com/eliottcassidy2000/math/blob/24f55719aabc88032f50e2db893694bfe06a63f9/01-canon/theorems/THM-3120-row-pole-prefix-newton-flag-positivity.md) suggested normalizing into a positive coefficient ledger before adding the signed higher terms.
- [The sharp-boundary hyper-Bessel/Laguerre–Pólya pattern](https://github.com/eliottcassidy2000/math/blob/24f55719aabc88032f50e2db893694bfe06a63f9/01-canon/theorems/THM-2023-gmc2-hyperbessel-boundary-laguerre-polya.md) suggested separating finite tests from a genuine all-orders positivity conclusion.
