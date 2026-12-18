# Uniform error bounds for a scalar on two Frobenius clocks

This quantifies the [two-clock scalar rigidity and transverse repair](https://github.com/eliottcassidy2000/math/blob/26bcbcdc79b29f6e39d384fedad210b69c0292e4/research/absolute-shtuka-two-clock-scalar-height-rigidity.md). No exact unrestricted minimax formula is asserted. This is a result on a finite suspension model, not a global shtuka height inequality.

Use the same independent log times a=log p, b=log q, marked returns, and finite charge arrays h_i and k_j. For a continuous real cocycle C on the product flow, let ε be its uniform error on all marked returns, with the two arrays weighted equally. Write mean charges h̄,k̄ and let u,v be the centered periodic discrete primitives, extended piecewise linearly to U,V on their respective circles.

## An exact mean obstruction

Every continuous cocycle on this compact flow has a uniform limiting rate d. Here is a direct proof that does not assume it is a coboundary. Fix λ>0 and set B(x)=λ^(-1)∫_0^λ C(s,x)ds, f(x)=C(λ,x)/λ. The cocycle identity gives

    C(t,x) = ∫_0^t f(F_s x)ds − B(F_t x)+B(x).

Indeed integrate C(λ,F_s x)=C(λ+s,x)−C(s,x) and subtract the two moved integration endpoints. The flow is a translation with two rationally independent frequencies; trigonometric polynomials give uniform convergence of time averages to their Haar means, and then uniform approximation gives it for continuous f. The bounded endpoint term vanishes after division by elapsed time. Thus d exists and is common to all starting states.

Iterating the p-return for whole marked circuits gives |ad−h̄|≤ε; the q-return gives |bd−k̄|≤ε. Eliminating d yields the exact mean obstruction

    ε ≥ |b h̄ − a k̄|/(a+b).

This bound is attained when both charge arrays are constant, even if their mean rates differ. It is only a lower bound for general arrays.

## A computable upper bound retaining transverse changes

Take C(t,x,y)=dt+α Δ_t U(x)+β Δ_t V(y) with real α,β. At a p-mark i the error takes values in

    da + α(h_i−h̄)−h_i + β·range(Δ_a V),

and at a q-mark j the corresponding range is

    db + β(k_j−k̄)−k_j + α·range(Δ_b U).

Each transverse range is an interval. Its endpoints are found exactly by evaluating at the breakpoints of the primitive and at those same breakpoints translated backward by the return time: between them the change is affine. Impose both signed error inequalities at both interval endpoints for every mark. Minimizing ε over d,α,β is therefore a finite three-variable linear program plus its epigraph coordinate. The endpoints suffice for any signs of α,β. This is the exact minimum **within this family** and an upper bound on the unrestricted problem. In particular α=β=0 recovers the constant drift comparison, while α=β=1 keeps both local primitives. When the mean rates agree, the latter choice has error at most max(osc U,osc V) and the exact transverse intervals can make it smaller.

The mean obstruction requires no arithmetic hypothesis besides the independent clocks, and the upper bound keeps the same named transverse primitive at every return. Neither argument supplies the cross-prime product inequality.
