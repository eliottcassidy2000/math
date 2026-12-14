# Grassmann-circuit precision reversals: the logarithmic edge and the substep law

Fix a prime power q=p^f≥3 and let m grow in the named transvection circuit comparing two-planes and their complementary chart. Take the base-p logarithm of the dual norm-image size minus the original one, at precision mod p^(fa). Define γ∈(1/(q+1),1) and λ>0 by

    H(γ) + (1−γ) log q = log(q−1),
    λ = log(q γ/(1−γ)),

where H is binary entropy with natural logarithms. The number R_m of strict comparison reversals at these field-sized precision steps, ignoring ties, satisfies

    R_m = γ m − (3/(2λ)) log m + O_q(1).

More precisely the late alternating window starts at precision index (1−γ)m + (3/(2λ))log m + O_q(1); before it the sign is negative after the first separating read, which is positive. A local ratio below even determines the position to o(1) before parity rounding. This sharpens the [entropy transition with an O(log m) window](https://github.com/eliottcassidy2000/math/blob/64c3425bf955fa99c76dbcb44112a3935f4661f0/research/grassmann_nonbinary_circuit_norm_entropy_transition_20261214.md), complements the [odd-field lower bound](https://github.com/eliottcassidy2000/math/blob/32c60afae1df8d1fae7231597ecdb36c5514ff57/research/ramanujan_grassmann_odd_field_precision_reversal_tail_20261214.md), and is not a statement about the binary case, where the [full alternating window is exact](https://github.com/eliottcassidy2000/math/blob/1905576abbcf741257e342fced11d5c75427d843/research/ramanujan_grassmann_binary_circuit_unbounded_precision_reversals_20261214.md).

## Separate the one-sided baseline from the alternating coefficient

Let D(X) be the signed dual-minus-original plane-count polynomial from the [full orbit histogram](https://github.com/eliottcassidy2000/math/blob/0b7ef6d9c6302d16e2ae183223c601ae97b3ff5b/research/grassmann_circuit_two_plane_prime_power_norm_histogram_20261214.md), indexed by correction rank. Put U=q^(m−1)/(q−1), α=1−1/q, β=1/q. Write L_a for the signed log-image size divided by f. Equal total orbit counts give
     
    L_a = L_infinity + sum_(i>a) (i−a) O_i,
    O_i = [X^(m−i)] D(X) / q^(m−i),

where O_i counts signed orbits at stabilizer exponent i. Put h=m−a−1. For 0≤h≤m−3 the tail sum uses only plane ranks at most h. The exceptional circuit correction in D starts at rank m−2, so the relevant coefficient comes from

    D(−x/q)/U =
      (q^m+q/x)(1+x/q)^m − (q/x+1)(1+x)^m
      + terms of degree at least m−2.

Expand (1+x/q)^m=(α+β(1+x))^m. For j≥2 the summand after division by (1+x)^2 has positive coefficients. Define

    P_h = sum_(j≥h+2) binom(m,j) α^(m−j) β^j binom(j−2,h).

The j=0 and 1 terms give respectively (−1)^h(h+1)α^m and (−1)^h mβ α^(m−1) at degree h. Substitution into the tail sum, and adding the stabilized log-image formula from the orbit histogram, gives the exact split

    L_(m−h−1)/U = T_h + (−1)^h W_h,
    T_h = α^(m−1)(q^(m−1)−1)[(h−m+3)(q−1)+1],
    W_h = q^m P_h + q P_(h+1)
            − q binom(m−2,h+1) − binom(m−2,h).

In particular T_h<0 for every h≤m−4. This split is useful because the transition compares one positive binomial contribution to a one-sided baseline rather than two signed sums of many similar terms.

## The bounded-width threshold

Write F_h=q^(m−h)binom(m,h). The identity
     
    P_h / (binom(m,h) β^h)
      = E[Y(Y−1)/((h+Y)(h+Y−1))],  Y∼Bin(m−h,β),

uses zero for the ratio when its denominator vanishes. It follows by factoring binom(m,j)binom(j,h) and canceling j(j−1). In particular P_h is at most binom(m,h)β^h and at least that quantity times (m−h)(m−h−1)β²/(m(m−1)).

Fix a small ε>0 with γ−ε above 1/(q+1), and with γ+ε below 1. When h≤(γ−ε)m, F_h exceeds (q−1)^m exponentially uniformly: the logarithm is concave in h, and both endpoint exponential rates are positive. Thus W_h is positive and dominates T_h and the subtracted binomials (which are at most (q+1)2^m). When h≥(γ+ε)m and h≤m−4, the positive terms are exponentially below (q−1)^m. The subtracted binomials are too for q>3; for q=3, γ>1/2 and the entropy bound on that binomial tail suffices. Hence L_(m−h−1)<0 there. Mod p^f is a tie and mod p^(2f) is positive by the first-separation theorem.

Inside that compact transition region, W_h is between two positive q-dependent multiples of F_h. For the lower bound use the displayed binomial expectation and note that the subtracted binomials are O_q(binom(m,h)), exponentially smaller than F_h. The next P term does not affect comparability. Also −T_h is between two positive multiples of m(q−1)^m. In this region F_h decreases with ratio bounded away from one; its exact ratio is (m−h)/(q(h+1)). Stirling gives, for h=γm+O(log m),

    log(F_h / (m(q−1)^m)) =
      −λ(h−γm) − (3/2)log m + O_q(1).

Thus all signs are alternating below h*=γm−3log(m)/(2λ)−O_q(1), and negative above h*+O_q(1) through m−4. This gives the claimed bounded-width transition and the reversal count.

## The local threshold within the window

For h=h*+O(1), the binomial ratio in the expectation converges in probability to ((1−γ)/(1+(q−1)γ))² and is bounded by one. The next P term and both binomial subtractions are exponentially smaller than the leading term. Therefore

    W_h / (−T_h) =
      [C_q + o(1)] exp(−λ(h−h*)),
    C_q = (1−γ)/[(1+(q−1)γ)^2 sqrt(2π γ(1−γ))].

For odd h the two terms have the same negative sign there. For even h the sign is positive on the lower side of h*+log(C_q)/λ, negative on the higher side, with only an o(1) uncertainty at the boundary before rounding. Equivalently, for all large m the largest late positive even h is that real threshold rounded down to an even integer after an o(1) perturbation. The initial positive read and final negative plateau then give R_m = (largest late positive even h)+3. If a tie occurs exactly at an even boundary, take the largest strictly positive even h.

An integer histogram replay gives the following R_m at m=512: 411, 337, 283, 215, 171 for q=3,4,5,7,9 respectively. The corresponding leading fractions are approximately 0.811, 0.667, 0.564, 0.430, 0.348. These are counts along the field-sized sequence for q=p^f, not a count of every intermediate p-adic step.

The archive [signed Bernoulli edge-pair note](https://github.com/eliottcassidy2000/math/blob/c0f196cd69d80626e85fa5b41347c4b6c379af60/01-canon/theorems/THM-732-disc-v-bernoulli-edge-pair-dedekind-form-exact-certificates-far-element-tail.md) retains the endpoint sign before controlling its tail. Here the exact comparable split is a stabilized baseline and a binomial coefficient with a marked alternating sign; its polynomial prefactor explains the logarithmic displacement. This is a finite shared-frame norm comparison, not an absolute-shtuka construction.

## Inside a field-sized step: exactly where the raw p-adic comparison crosses

The logarithmic onset also appears in [a concurrent derivation](https://github.com/eliottcassidy2000/math/blob/f12b1868cd40ac075a0c0fd4a756482e68cdc8c3/research/grassmann_nonbinary_norm_transition_log_shift_and_rounding_20261214.md). There is a further distinction when f>1: the field-sized observations do not identify **which** intermediate p-adic step changes the order.

For h/m→x strictly between 0 and γ, set a=m−h−1. In this bulk range the baseline is exponentially smaller than W_h. The same binomial expectation used above converges uniformly on compact subintervals to ((1−x)/(1+(q−1)x))², so consecutive normalized coefficients satisfy

    |L_(a+1) / L_a| → q x/(1−x).

They have opposite signs. The actual signed log image size is affine between the field-sized endpoints: a stabilizer q^i has valuation f i, so there is no Smith turn strictly between fa and f(a+1). The zero is therefore at fractional position

    ξ(x) = (1−x)/(1+(q−1)x)

through the interval, measured from mod p^(fa). This interpolation is for the log image sizes, not the images themselves.

Consequently put δ_j=(f−j)/(f+(q−1)j) for j=0,…,f. For each r=0,…,f−1 the number of reversals strictly between consecutive raw precisions fa+r and fa+r+1, summed over a, is

    m · (min(γ,δ_r) − min(γ,δ_(r+1))) + o(m).

Proof: ξ is decreasing, and r/f<ξ(x)<(r+1)/f exactly when δ_(r+1)<x<δ_r. On any compact piece avoiding the finitely many boundary values and the entropy edge, the sign comparison holds uniformly. The omitted x intervals can have arbitrarily small total length; exact ties at raw integer precisions can only affect o(m) terms by the same argument. Outside the alternating range there are only O(log m) edge terms plus the single initial reversal. No additional sign change can occur in a field-sized step with nonzero equal-sign endpoints, because the signed log is affine there.

For F₄, γ=2/3 and δ₁=1/5, so the first raw step sees a reversal density 7/15 and the second a density 1/5; they add to 2/3. At m=512 an exact integer histogram gives 235 first-step reversals and 102 second-step reversals, with no intervening ties. The corresponding histograms are (88,73,30) for F₈, (120,51) for F₉ and (18,51,20,10) for F₁₆. This substep distribution is independent of any choice of frame coordinates once the same named circuit norm is fixed.
