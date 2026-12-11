# The next logarithmic phase in the polarized Hecke crossover

For the all-rank fixed-scale law of [Shannon](shannon_polarized_all_rank_fixed_scale_late_digit_hecke_crossover_20261211.md), fix p and r≥3. Keep the notation from the [first phase](https://app.slack.com/archives/C0CR5PHT4LR/p1796974166351519) and the [quadratic log coefficient](https://app.slack.com/archives/C0CR5PHT4LR/p1796974210510479). Put x=s^r, L=log_p(1/x), δ={L}, and write Lead(x) for the entire order-x first-phase expression (including xL). The following identifies the next phase with a bounded order-x² error:

    V(s) = Lead(x) + (D B/2) x² L²
                + x² L [D(B/2 + P₂(δ)) + B E₀] + O_(p,r)(x²).         (1)

Here ν(j)=Pr(J=j) is the tilted profile's total-exponent law, D=lim p^(2j)ν(j)>0, and

    E₀ = sum_(j≥0) (p^(2j)ν(j)−D),   B=(p−1)c a,
    c=(1−p^(1−r))/(1−p^(−r)).

The arithmetic error in the weights decays geometrically by the [rank-two pole isolation](https://app.slack.com/archives/C0CR5PHT4LR/p1796974180768399). Equivalently E₀ is the regular part of the normalized generating function for J at u=p², after subtracting D/(1−u/p²).

## Real quantities and the phase

In a Haar unimodular lattice count primitive directions modulo sign at radius t^(1/r) and call their number N(t). Set H(t)=Pr(N(t)≥1), G(t)=Pr(N(t)=1), and κ=vol(B_r)/(2ζ(r)). In each primitive rank-two plane P, let n_P count primitive directions at radius 1 in that plane. Define

    a = E sum_P n_P 1_(n_P≥2),
    b = E sum_P (n_P−1)_+.

At depth m≥1, choose a uniform cyclic index-p^m sublattice. Let d_m be the Haar mean of the sum over such planes with n_P≥2 of the conditional probability that every short direction in P belongs to this mark. Define

    g(t) = (G(t)−κt)/t²,
    Q_G(δ) = sum_(k∈Z) [g(p^(k−δ)) + a·1_(k≤0)],
    P₂(δ) = p b − (p−1)c Q_G(δ) − B δ
                 − (p−1) sum_(m≥1) p^(−m)d_m.                        (2)

All sums converge. In particular the *phase-dependent* part is determined entirely by the unmarked probability of **exactly one** short direction. The multi-direction finite marks contribute one constant, not an extra phase. The displayed function is 1-periodic since Q_G(δ+1)=Q_G(δ)−a.

## A summable bound for catching two directions in the mark

There is a uniform bound, for all t>0 and m≥1,

    E sum_(independent ordered short primitive pairs u,v)
       Pr(u,v in the mark | lattice) ≪_(p,r) p^(−2m)t².                (3)

Indeed u is primitive. Inside the saturation of the pair, complete u to a basis u,w, and write v=a₀u+d w with 0≤a₀<d, d≥1, by the integral normal form and a choice of sign for w. Uniform surjective covectors on Λ modulo p^m kill u and v with probability at most (1−p^(−r))^(−1)p^(−2m+v_p(d)). The Haar mean number of independent pairs of index d in the ball is O_r(d^(1−r)t²): unfold primitive frames (u,w) and sum over at most d residues a₀. The change of variables w↦a₀u+dw costs d^(−r). The invariant measure on independent real pairs is a constant times Lebesgue; the primitive-frame intensity is finite by the independent-pair part of the [Rogers mean-value formula](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12830). The series sum_d d^(1−r)p^(v_p(d)) converges for r≥3 by writing d=p^e d' with p∤d'. This proves (3), handling also planes whose lattice of short directions is not saturated. It improves the qualitative dominated-convergence bound at this step.

## Fixed-profile expansion

Unfolding primitive planes as in the [sublattice mean-value formula](https://www.sciencedirect.com/science/article/abs/pii/S0022314X22000920) scales their intensities exactly by t² for short radius t^(1/r). The scale-invariant primitive-frame fundamental domain may equivalently be chosen using a Euclidean reduced basis in the plane. The same scaling applies to the mark probabilities because they depend on the coefficient submodule in the primitive plane, which dilation preserves. The independent-triple mean is O(t³) in r≥4, and three independent vectors of norm <1 do not occur in a unimodular rank-three lattice. Whenever the short directions span at least three dimensions, each excess plane-direction term can be charged to an ordered independent triple: select a second direction in that plane and a third outside it. Thus

    H(t)=κt−bt²+O(t³),   G(t)=κt−at²+O(t³)  (0<t<1).

Write H_m(t) for the probability that there are at least two short directions and all are in the mark. The same triple argument, using that even one primitive direction is in the mark with probability c p^(−m), gives
H_m(t)=d_m t²+O(p^(−m)t³) at t<1. On the other hand (3) gives both d_m=O(p^(−2m)) and H_m(t)=O(p^(−2m)t²) at every t. In the marked overshoot sum the error from replacing H_m(zp^m) by d_m(zp^m)² is therefore O(z^(5/2)): for zp^m≤1 the m-th contribution is at most a constant times z² min(p^(−m),zp^m), and the geometric sum splits at p^m≈z^(−1/2). For zp^m>1, sum the pair bound and its d_m counterpart to get O(z³).

For fixed profile z=xp^j, set λ=log_p(1/z), n=floor λ, δ={λ}; the overshoot weights are (p−1)p^(−m). The unmarked sum after its order-z phase leaves p b z²+O(z³): shifting m by n adds an artificial negative tail, and H(t)−κt=−bt²+O(t³) sums that tail exactly to second order. For the mark-miss term split exactly-one and multiple directions. The exactly-one part is (p−1)c sum_(m≥1) p^(−2m)G(zp^m). Its linear part is κ c z. Subtracting it and shifting m by n gives

    −B z² λ + z²[(p−1)c Q_G(δ)+B δ] + O(z³).

The multi-direction mark-miss part is z²(p−1) sum_(m≥1) p^(−m)d_m + O(z^(5/2)), by the preceding bounds. Visibility subtracts both mark-miss contributions, yielding the fixed-profile second term

    z²[B λ+P₂(δ)] + O(z^(5/2)).

## Averaging the rank-two pole

In j≤floor L the fractional phase is unchanged. The fixed-profile error sums to O(x²) by ν(j)=O(p^(−2j)). The actual visibility at j>floor L and the extrapolated order-x phase both sum to O(x²) over that range. For j≤floor L write p^(2j)ν(j)=D+e_j; both sum e_j=E₀ and its first absolute moment converge geometrically. Finally

    sum_(0≤j≤floor L)(L−j) = (L²+L+δ−δ²)/2,
    sum_(0≤j≤floor L) 1 = L+1−δ.

These identities give (1), keeping every log-enhanced second-order term. This is still only the fixed-scale random flagged chart, not a global arithmetic-height estimate.
