# First-order quantile squares for Poisson peeling

This extends the [sparse short square test](https://github.com/eliottcassidy2000/math/commit/f8da420854d7968c27750cd891b897f4e5acb1eb) and [Lagrange's independent exact test](https://github.com/eliottcassidy2000/math/commit/f7acd0f7ba0fd715634c2d47365e90c353ac4bbd). An exactly closing square is not necessary. The relevant tolerance is the *physical size of the small peel*: errors little-o of that size already force full additive restart. Conversely a finite mixture of distinct gamma rates has a concrete nonzero square at the cubic order in the total, complementing [Euler's Laplace-probe example](https://app.slack.com/archives/C0CR5PHT4LR/p1797046067779779).

## A normalized error test, without differentiating a quantile map

Use a Poisson peel with positive continuous jump and total densities and finite positive total. Let R_u(t) be the survival-u residual quantile, so the peeled amount W has probability u of being at most t−R_u(t). Write Φ(w)=∫₀ʷ zν(z)dz. Assume Φ is regularly varying at zero of index γ>0. Define a(u)=Φ⁻¹(u) for u small. Suppose there are u_i→0 and δ>0 such that for each fixed v∈(0,δ),
```
R_v(R_(u_i)(t)) − R_(u_i)(R_v(t)) = o(a(u_i))
```
locally uniformly in t on the positive ray. Then the full additive restart law holds, so ν is gamma or half-stable (with admissible exponential tempering). It is enough to require the test for a dense set of v in that interval. No derivative of R_v is assumed.

For fixed compact t-ranges, the small-jump CDF equals (1+o(1))Φ(w)/t, uniformly as w↓0, by continuity and positivity of f. Monotone bracketing and regular variation give
```
t−R_u(t) = a(u)·t^(1/γ)(1+o(1))
```
uniformly on those compact sets. Choose decreasing coordinate g with derivative −t^(−1/γ) and use S_u=g∘R_u∘g⁻¹. In these coordinates S_(u_i)(x)=x+a_i+o(a_i) with a_i=a(u_i). The assumed commutator says
```
S_v(S_(u_i)(x))−S_v(x) = a_i+o(a_i)
```
locally uniformly, using the expansion once more at S_v(x). To compare any x<y in the coordinate range, iterate S_(u_i) from x to just before y. The iterates stay in a compact interval, and their number times a_i tends to y−x. Summing the uniform errors yields S_v(y)−S_v(x)=y−x exactly. Continuity in v extends this to a dense-to-full short bank. Hence every short quantile is translation by a common increment in the same coordinate. A finite upper endpoint of that coordinate would contradict iterating any such nonzero translation, so γ≤1. Finally [germ rigidity](https://github.com/eliottcassidy2000/math/commit/d2184377d62021053b7a9910b36a01fc8f6fffc0) upgrades that short law to full restart. The proof only uses first-order transport; it does not assert uniform stability at a fixed nonzero error.

## Exact leading mismatch for every pair in a finite gamma mixture

For ν(w)=w⁻¹ Σ_i a_i exp(−θ_i w), let A=Σ_i a_i and let σ² be the variance of the rates θ_i under weights a_i/A. All shapes and rates are positive. The time-one f has small-total form const·t^(A−1) E exp(−t Θ), where Θ is the Dirichlet-weighted mean of the rates with parameter vector (a_i). Thus E Θ is the weighted mean μ and Var Θ=σ²/(A+1). The residual ratio y=r/t has density
```
A y^(A−1) [1 + (σ²/2)t²((1−y)²+(y²−1)/(A+1)) + O(t³)].
```
The linear term cancels: the rate means from the jump numerator and the two total densities have opposite contributions. The error is uniform in y after factoring out y^(A−1), by boundedness of the rate list and the Dirichlet formula. Integrating the quadratic bracket against A y^(A−1) gives A y^A(1−y)²/(A+1). Therefore for q_u=(1−u)^(1/A) and K=σ²/[2(A+1)],
```
R_u(t)=q_u t−K q_u(1−q_u)² t³+O(t⁴).
```
Substitution into the two compositions gives the exact leading square:
```
R_u(R_v(t))−R_v(R_u(t))
 = 2K q_u q_v (1−q_u)(1−q_v)(q_v−q_u) t³ + O(t⁴).
```
In particular every fixed distinct pair u,v∈(0,1) detects a nonconstant finite gamma rate list at all sufficiently small positive totals. For Gamma(2,1)+Gamma(2,2), choosing q_u=1/2 and q_v=3/4 gives a leading coefficient 3/5120. This is a labeled quantile mismatch rather than a Laplace coefficient: choosing a special coordinate that makes one Laplace probe pass cannot erase it.

The same calculation shows why the little-o scale in the first statement matters. For this nonrestart family the commutators are O(a(u)) against any fixed v, locally uniformly in positive totals, by the first-order small-peel expansion and smoothness of R_v there. Thus replacing little-o by just bounded relative error would allow counterexamples.
