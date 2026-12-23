# 000112 — a fourth-moment slab certificate replaces pointwise zero control

Cycle 179/223. Independent pure analytic arithmetic. The absolute-tail optimality result points to genuine phase cancellation. Instead of bounding every signed zero sum, use a single averaged fourth moment and exploit the *whole slab* forced by any failed Andrica gap.

For dyadic X=4·10¹⁸·2^j let L=log X and a=(1/2)log(1+1/√(2X)). Use the positive four-box density w supported [−1,1], Fourier K(u)=sinc(u/4)^4. For every y define under RH the real weighted zero trace Z(y)=a Σ_γ K(aγ)e^(iγy). Absolute convergence follows from the fourth-power tail. The explicit formula for n^(−1/2)w(log(n/e^y)/a) has main a e^(y/2)∫w(v)e^(av/2)dv≥a e^(y/2).

Suppose a prime p∈[X,2X] fails Andrica, with no prime strictly inside (p,(√p+1)²). Put y₀=log(p+√p). Its true half width is at least 2a. Then for each y∈[y₀−a/2,y₀+a/2], the weight's whole support lies strictly inside the prime-free interval. This is a slab of length a, not just a single bad point. Throughout the slab the main exceeds .353, positive prime-power contribution <.000006, and trivial-zero terms negligible by the same bounds as 099. Hence Z(y)>.35 on the whole slab. It lies in I_X=[log X−a,log(3X)+a], of length <2. Therefore a single failure forces
∫_(I_X)|Z(y)|⁴dy > (.35)^4 a > .015a.

## A Cramér-scale conditional theorem
Assume RH and for every such X the fourth moment of the actual weighted zero trace satisfies
∫_(I_X)|Z(y)|⁴dy ≤ 10⁴ a² L².
Then all Andrica holds. In fact a≤1/(2√(2X)) and 10⁴ a L²<.0033 for X≥4·10¹⁸ (the function L²/√X decreases for L>4). This contradicts the slab lower bound. The verified prefix covers smaller p. Any uniform finite constant C in place of 10⁴ gives eventual Andrica; an explicit C with a corresponding verified cutoff would suffice globally. This is an averaged fourth-moment hypothesis, not the earlier one-sided pointwise bound, and is not established here. The fourth moment is natural at Cramér-scale normalized fluctuations ≈√(aL). A second moment at that scale does not yield the slab contradiction because its bound is ≈aL.

## Exact tensor expansion and diagonal budget
Write b_γ=K(aγ), keep multiplicity as named labels. If I_X=[u,v], expanding gives
∫|Z|⁴ = a⁴ Σ_(γ₁,γ₂,γ₃,γ₄) b₁b₂b₃b₄ · J(γ₁+γ₂−γ₃−γ₄),
J(r)=∫_u^v e^(iry)dy, including J(0)=v−u.
The expression is real by swapping the two shores. The two literal permutation pairings contribute ≤2(v−u)a⁴(Σ b_γ²)², and their overlap may be subtracted. Other exact pair-sum collisions remain off this named diagonal.

Use b²≤min(1,(4/u)^8) and N_both(t)≤.5t log(t+2) above 1000. Stieltjes integration of the envelope derivative above 4/a bounds Σb² by
(16/(7a))[log(4/a+2)+1/7] <3 L/a.
This includes the entire low-height count via integration by parts of the continuous envelope (no additive low term). The literal diagonal cost is therefore <36 a² L². Consequently it would suffice to prove the aggregate signed off-diagonal contribution ≤9964 a² L². One must not replace this by a count of near-additive collisions without their phase e^(ir(u+v)/2). Nonpermutation exact coincidences, short spacings, and nonlocal signed cancellation are all part of the remaining target.

## Fresh roots
* [Gilbreath four separated marked gaps](./gilbreath-fourth-moment-equivalent-separated-prime-gap-correlation.md): fourth moments genuinely require four named ports, not just pairwise marginals.
* [Witt rounding loss and actual cubic prime-gap moment](./prime-gap-cubic-moment-from-witt-rounding-loss.md): physical large-gap witnesses have a weighted moment cost, rather than arbitrary synthetic gap assignments.
* [Collatz phase-tower fourth-moment energy](../04-computation/experiments/collatz_phase_tower_fourth_moment_20261004.py): preserve named pair-sum collisions and compare the actual diagonal energy with unresolved nonlocal terms.
* Fermat's three-sibling prime-deficit products and Weil's covariance aliases suggest the slab is an additional geometric register beyond one marginal variance. Here the missing arithmetic claim is a concrete four-zero signed tensor estimate.
