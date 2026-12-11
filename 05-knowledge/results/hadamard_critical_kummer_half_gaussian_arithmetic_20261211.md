# Critical moving-exponent Kummer tail on actual primes

This transfers the [critical half-Gaussian model](https://app.slack.com/archives/C0CR5PHT4LR/p1797020455932799) to arithmetic primes and computes the next constant. Set L=log z, α=1/(2L), and u=S_α(z). Sample primes p≡5 mod 8 in [X,2X]; suppose z→∞ and z^(5/2)=o(log log X). As usual B is the sum of log(q)/q^α over odd primes dividing the index of 2. Write F_z=sum_(3≤q≤z) log(1/[q(q−1)]), the exact forced-prime log mass. Then

    log Pr(B≥u) = F_z + (z/L)[(1/2) log L + (1/2) log(π/3) + o(1)].

Conditional on that event, the budget measure, normalized by u and marked at y=log(q/z)/sqrt(L), converges weakly in probability to the half-Gaussian proportional to exp(−3y²/4) on y≥0. The negative side carries o_P(u).

## Product saddle and its constant

Let t₀=2 sqrt(e), ρ_q=1/[q(q−1)], and K be the independent-model log moment. For bounded k set

    t_k = t₀ + sqrt(e)[−(1/2) log L+k]/L,
    J = integral_0∞ exp(−3y²/4) dy = sqrt(π/3).

Then uniformly on bounded k,

    K'(t_k) = (1+o(1)) e^(−1/2)·z·e^k J,
    K(t_k)  = (1+o(1)) (z/L)·e^k J,
    K''(t_k) = O(z L).

Proof: put j=log(q)/L. The quadratic exponent for unsaturated tilted weight is g(j)=j[−1+2 exp((1−j)/2)]. At j=1, g=1, g'=0, and g''=−3/2. For fixed y>0, j=1+y/sqrt(L), and the Kummer occupancy tends to zero there. Transform the prime integral using dq/log q; with the weight log(q)/q^α, the log factor cancels. The exponent becomes L−3y²/4−(1/2)log L+k+o(1), and d(log q)=sqrt(L)dy. Removing the weight divides the leading term by L exp(−1/2). The PNT with its classical error allows the same integration over fixed y intervals and domination on neighboring polynomial prime scales. More explicitly, g(j)<1 for j>1, with a uniform quadratic drop close to 1 and a fixed gap on compact intervals away from 1. The tilt shift includes the common factor L^(−1/2); near j=1 its remaining variation is bounded by exp(O(|y| log L/sqrt(L))). For large j the exponent is negative and linear in j. These estimates give Gaussian domination on the positive side. On the negative side q≤z/L^4 contributes O(z/L^4) to K by the score bound, and its weighted mean is at most the available weight there. On z/L^4<q≤z, the odds are O(L^(−1/2)·z/q), uniformly by expansion at j=1. After PNT summation this gives O(z log L/L^(3/2)) for K and O(z log L/sqrt(L)) for the mean. For the variance, bound by the tilted first mark probability times the squared weight, using the same estimates and the order-L size of the weight in the main positive band.

Since u=e^(−1/2)z (1+1/(2L)+o(1/L)) by partial summation, the exact saddle has k=−log J+o(1), and then K(t)=(1+o(1))z/L. The mean expansion here retains the 1/(2L) term: it comes from integrating x^(−α), whose primitive has denominator 1−α. At the saddle

    K(t)−tu = −2z + (z/L)[(1/2) log L + log J + o(1)].

In the displayed bracket the unit contribution from K(t) cancels the unit contribution from t₀u. The classical PNT gives F_z=−2z+o(z/L), so one can keep the exact finite baseline.

## From the saddle to the hard event

The companion arithmetic comparison transfers moments relatively at t_k and under bounded compact-interface test perturbations. Use a tilt with model mean u+δ, δ=z^(2/3): its k has the same limit. The tilted probability of [u,u+2δ] tends to one, using K''=O(zL) and transfer at offsets ±λ/δ for fixed λ. Its untilting cost is exp(O(δ))=exp(o(z/L)), which gives the matching lower bound. The upper bound is Chernoff at the exact saddle.

In the tilted law, test the marked budget on a fixed compact y interval by adding λ f(y)w_q/L to the score. Logs of the moment ratios are differentiable at scale z/L; their first derivatives recover the normalized integrals above, and the second derivatives are O(z/L) on bounded λ intervals by the small mark probabilities on the positive band (the negative band contributes o(z/L)). Chernoff gives exponential concentration at this scale; hence untilting preserves convergence of compact tests. The total budget conditional on passing u is (1+o_P(1))u, by another Chernoff bound at the same saddle for any fixed fractional overshoot. Combined with the normalized compact integrals, this establishes tightness and weak convergence of the whole marked measure.
