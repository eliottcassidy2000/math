# A large spine load has a marked Poisson–Dirichlet part and a tilted interior

Work in the limiting Project 03 marked-spine process, at fixed mark depth t>0. Write λ=π², S for its total jump load, r for a jump's position and y for its size. Combine the [large-total Poisson–Dirichlet law](https://github.com/eliottcassidy2000/abstract-structures/blob/27eb91f2aa1a0e4d35644331980e6102169ad2f8/research/project03-large-total-spine-poisson-dirichlet-law.md) and the [single-jump localization law](https://github.com/eliottcassidy2000/abstract-structures/blob/0ab2e99f2c53f181e311eca3c5449566b39b5ea5/research/project03-marked-frontier-largest-side-jump.md).

Conditional on S>x, take the pieces in size-biased order. The limiting normalized sizes A_i are GEM(0,2), and, jointly, their marks **y_i r_i are independent Exp(2λ)**, independent of the sizes. Equivalently the ith position in x-scaled coordinates is E_i/A_i, with independent E_i∼Exp(2λ). The total overshoot S−x is independently Exp(λ). For each fixed 0<ε<t, the point process strictly beyond ε, on its original space and size scales, converges in total variation to the **exponentially tilted Poisson process** with intensity e^(λy)ν(dr,dy) there. This interior process is independent in the limit of the overshoot and of the marked large pieces.

Finally let ε↓0 *after* that conditional limit. If V_ε is the limiting interior load on r>ε, then **ε V_ε converges to Gamma(shape 2, rate 2λ)**. Thus the unscaled interior is not merely a bounded correction uniformly down to the root. The order of scaling and conditioning matters.

## Mark each macroscopic piece before normalizing

The joint Lévy density is 4(1−r)^−3 Σ_j λ_j exp(−λ_j y/(1−r)^2), with λ_j=π²(2j+1)². Conditional on y in the leading spectral mode, the coordinate v=y((1−r)^−2−1) has *exactly* the Exp(λ) density truncated at y((1−t)^−2−1); the Jacobian cancels the factor (1−r)^−3. Higher modes conditional on y have total probability tending to zero exponentially as y→∞. Hence y r converges to Exp(2λ). Given all jump sizes, their locations are independent by Poisson marking; size-biased sampling depends only on the sizes. For each fixed number of picks the size-biased limit in the linked result keeps every normalized selected size positive almost surely. This proves joint convergence with the independent exponential marks. The statement extends to any finite number of ranked sizes because the remaining fraction after j picks tends to zero in probability as j increases. It also gives joint independence of the overshoot: to test S−x>h, apply the size/mark limit at threshold x+h and multiply by the tail ratio, which tends to exp(−λh).

## The fixed interior strip is a tilted process

Split at ε, giving independent loads Z and V on the near and far strips. The near strip alone has tail C_ε x exp(−λx) with C_ε=16 sin²(πε/2). The far strip has an exponential moment at a rate strictly greater than λ because its first spectral rate is λ/(1−ε)^2. The exact conditional likelihood of any far configuration of total v, relative to its unconditional law, is proportional to Pr(Z>x−v). Dividing by Pr(Z>x), the ratio tends to exp(λv). Moreover the upper tail bound C(1+z)exp(−λz) for z≥0, and the trivial bound for z<0, dominate the ratio by C' exp(λv) at all v≥0, uniformly for large x. Dominated convergence gives normalized likelihood convergence in L¹, hence convergence in total variation. A Poisson likelihood tilted by exp(λv) has intensity exp(λy) times the old intensity, by the independent-increment Laplace functional. At each fixed v, the near-process limit at threshold x−v is unchanged and independent of the overshoot. The chance that any fixed number of size-biased macroscopic picks land on the far strip tends to zero, since V stays tight and every fixed remaining macroscopic fraction has a positive limit. The same likelihood bound justifies taking expectations jointly, establishing independence.

## Exact interior transform and a second scaling

Before tilting, the interior load has transform obtained by canceling the two spine transforms:
```
M_{ε,t}(u) = [cosh((1−t) sqrt(u)/2)/cosh((1−ε) sqrt(u)/2)]².
```
After tilting its Laplace transform is M_{ε,t}(u−λ)/M_{ε,t}(−λ); the denominator is sin²(πt/2)/sin²(πε/2). For u=ε w with fixed w≥0, analytic continuation via cos turns the numerator factor with depth t into a ratio tending to 1. The normalizing ratio at depth ε has limit
```
sin(πε/2) / cos((1−ε) sqrt(λ−εw)/2) → (1+w/(2λ))^(−1).
```
Squaring gives the gamma limit. Differentiating instead gives exact tilted mean [ (1−ε)cot(πε/2)−(1−t)cot(πt/2) ]/(2π), asymptotic to 1/(λ ε). These are ordered limits in the probability model for physical read banks, not a finite-bank rare-event estimate or a claim about the actual Lean rotation.
