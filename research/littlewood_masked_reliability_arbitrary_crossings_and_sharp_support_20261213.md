# Arbitrarily many crossings of equal-cut masked reliability curves

The [one-crossing construction and prescribed Rényi roots](https://github.com/eliottcassidy2000/abstract-structures/blob/84403a2468714cb582cf9d8d94a26fe75f654508/matrix-tournament/masked-products-prescribed-renyi-crossings.md) extend to arbitrary crossing count for the **actual optimized** two-error reliability curves. For every m≥0 there are equal-cut integer masks with exactly m transverse crossings and only m+4 distinct block widths in their union. This is the smallest support among pairs having no equality at the saturated endpoint and only simple dual roots in the accessible band. The crossings can be made to converge to the tilt exponents of any chosen distinct rational Rényi roots in (2/3,1), relative to a common baseline.

We work in the unit equilateral model of the [marked two-error reliability theorem](https://github.com/eliottcassidy2000/math/blob/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2/research/marked_block_matrix_two_error_reliability_curve_20261213.md). Here Δ=3/2. Subtract the shared scale term. The curve for X is
```
R_X(η)=min_(λ≥0) [F_X(λ)+2λη],
F_X(λ)=(Δ+λ) log₂ Σ_i p_i^q,  q=(1+λ)/(Δ+λ),
p_i=x_i²/S.
```
This concerns the spectral rate in that model, not a wire-construction upper bound and not a global gluing theorem.

## An upper bound on crossings survives optimization

Assume the two width laws are nonuniform and positive. For η>0 the minimizing multipliers λ_X(η) are unique, continuous and nonincreasing; this follows also by differentiating the log-sum-exp perspective. In fact
```
F_X''(λ) = (Δ−1)^2 Var_q(log p_i) / [(Δ+λ)^3 log 2] > 0,
```
where the tilted probabilities are proportional to p_i^q. At saturation the minimizing multiplier reaches zero. The envelope derivative with respect to η is 2λ_X, including at saturation.

Suppose F_A−F_B is nonzero at λ=0 and all its zeros with λ>0 are simple. At any equality R_A(η)=R_B(η) with η>0, the minimizing multipliers cannot be equal: a common positive multiplier would be a dual zero with equal first derivatives, and a common zero multiplier would give a saturated equality. Evaluating A and B at one another's minimizers gives strict inequalities
```
(F_A−F_B)(λ_A)<0,    (F_A−F_B)(λ_B)>0.
```
Thus between λ_A and λ_B there is a dual sign change. The primal crossing is transverse, with derivative 2(λ_A−λ_B). The intervals for successive primal crossings are disjoint in their interiors, in decreasing multiplier order. Indeed their orientations alternate; after an upward crossing the next downward crossing has its larger endpoint λ_B at most the former smaller endpoint λ_B, since λ_B is nonincreasing. After a downward crossing the same argument uses λ_A. Each primal crossing therefore consumes a different dual sign change. This proves the upper bound.

For equal S, dual signs are the signs of D(s)=Σ_A x^s−Σ_B x^s at s=2q∈[4/3,2). A nonzero exponential sum with J different effective widths has at most J−1 real zeros with multiplicity (divide by the smallest exponential, differentiate, and use Rolle inductively). The forced zeros at s=0,1,2 are outside the open band. Hence at most J−4 primal crossings under the stated hypotheses.

## Making all dual crossings survive

Choose m distinct rational numbers s_j∈(4/3,2), and use the geometric-width construction with exponent set T={0,1,2,s_1,…,s_m}. Explicitly let B=b^L for b≥2 integer and L clearing the denominators. At widths B^i use the signed coefficients of
```
P(z)=(z−1)(z−B)(z−B²) ∏_j(z−B^s_j)
```
as multiplicities. Positive coefficients go to A, negative to B's opposing mask (call it A'). Then D(s)=P(B^s), so these are all simple and the 0,1,2 matches give equal block counts, dimensions and squared norm. There are exactly m+4 widths and nonzero dual difference at λ=0.

Append M common copies of a fixed nonuniform baseline mask C to each side, using only two widths already present, for example C={1,B}. This leaves D unchanged and creates no extra distinct width. Put ε=1/M and denote A_X(q)=Σ_(x∈X) x^(2q). With the common additive term (Δ−1)log₂ M removed, each new dual is
```
G_(ε,X)(λ)=(Δ+λ){log₂[A_C(q)+ε A_X(q)]
                         −q log₂[S_C+ε S_X]}.
```
The common removed term is independent of λ, and S_A=S_A'. As ε→0 the duals approach the baseline smoothly on compact λ intervals. For any fixed η such that the baseline optimum λ_0 is positive and finite, strict convexity and the implicit function theorem make both optimizers λ_0+O(ε). Expanding the minimized values, the λ shift is absent to first order by stationarity. This gives
```
R_(M,C+A)(η)−R_(M,C+A')(η)
  = ε·(Δ+λ_0) D(2q(λ_0)) / [log 2 · A_C(q(λ_0))] + O(ε²).
```
The notation on the left means M copies of C plus the displayed added blocks, with the same shared scale removed. Thus at any finite sample of baseline multipliers, away from the chosen zeros, the optimized difference eventually has the exact expected signs.

Choose m+1 positive sample multipliers, one in each gap between dual crossings, and set their η values by η=−F_C'(λ_0)/2. These are positive: F_C' increases strictly to zero as λ→∞. Since η is strictly decreasing in λ, the primal sample signs alternate. For every sufficiently large integer M the primal curves have at least m crossings, and by the upper bound exactly m. Bracketing each prescribed root by arbitrarily close sample multipliers shows the individual crossing exponents converge to the corresponding baseline η values as M grows. In particular, for any finite collection of target exponents in the open, unsaturated baseline interval, rational choices of s_j and then sufficiently many common blocks can approximate all of them at once.

## Scope

The argument requires simple crossings and excludes an equality of the saturated tails. It proves arbitrary numbers of actual crossings, not persistence of tangencies, and does not claim exact finite-M locations. The dilution is an existence construction with integer multiplicities; it is not an efficient construction in the total block count.
