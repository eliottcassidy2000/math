# The small-increment germ already determines the entire additive peel clock

This extends [Kaczynski's automatic regularization for a monotone coordinate](https://github.com/eliottcassidy2000/math/commit/144fd10d9cbbf2b97f2a18d509ed062f848abd53). An additive clock does not need to be tested on the whole output law. A common CDF on any fixed arbitrarily short interval next to zero already forces the full restart law.

**Theorem.** Let a drift-free positive Poisson jump field have positive continuous Lévy density ν, with positive continuous density f for its finite positive total. Write r for the residual after deleting one size-biased jump from pinned total t. Suppose g is nonincreasing and nonconstant, with no regularity assumed. If for some ε>0
```
Pr(g(r)−g(t) ≤ u | total t) = J(u)       for every t>0 and 0<u<ε,
```
then g is smooth and strictly decreasing. Up to an affine rescaling of g, the only possibilities are
```
g(t)=−log t,   ν(w)=C w^(−1) exp(−θw),     θ>0;
g(t)=1/t,      ν(w)=C w^(−3/2) exp(−θw),   θ≥0.
```
In either case the increment law is independent of t on its *entire* range. This is exact germ agreement, not agreement of a finite number of asymptotic coefficients or a quantitative stability statement.

## The observed germ regularizes a merely monotone coordinate

The residual law has density p(t,r)=(t−r)ν(t−r)f(r)/(t f(t)), strictly positive for 0<r<t. Taking u down to zero in the common CDF shows the atom at zero is constant in t. It cannot be positive. Otherwise every t would have a nontrivial flat interval to its left at level g(t). By nonconstancy choose one such level strictly below a previous value, so its plateau has a finite positive left endpoint a. At a total t inside that plateau approaching a from above, its atom at zero tends to zero: the contributing jump lengths are at most t−a and the mass is bounded by a constant times ∫₀^(t−a) wν(w)dw. Contradiction. Any plateau would give a positive atom at its interior totals, so g is strict.

If g has a jump at r₀, let t decrease toward r₀ from the right. The bottom endpoint g(r₀+)−g(t) of the increment support gap enters (0,ε). It is in the support there by strict positivity of the residual law. For uncountably many t these are distinct lower endpoints of open gaps in the same observed support inside (0,ε), impossible. Hence g is continuous. Also g(0+)=∞: otherwise the increment support at small total t collapses toward zero and forces J(u)=1 for every u in the germ, incompatible with positive residual density at a fixed total. Thus J is continuous and strictly increasing there.

The sliding-average proof now works entirely inside the germ. Near any proposed residual r₀ choose a short interval of totals t>r₀ close enough that all g(r)−g(t) stay in (0,ε). Average J(g(r)−y) over the interval [a,b] of their g-values. As a function of g(r) the average has derivative J(g(r)−a)−J(g(r)−b)>0. As a function of r its derivative is the strictly negative integral of p(g⁻¹(y),r), by the residual CDF formula. Therefore g is C¹ and g'<0, with no differentiability assumed on f or ν.

## Small moves determine the clock coordinate

Put A(t)=−g'(t), and Φ(w)=∫₀^w zν(z)dz. If w_t(u) is the jump length corresponding to an increment u, then w_t(u)~u/A(t) and J(u)~Φ(w_t(u))/t. Comparing different totals and using monotonicity of Φ first shows A is nonincreasing; a plateau would make two inverse small jumps literally equal, contradicting their different t factors. By strictness and continuity, at any reference total t₀ the ratios A(t₀)/A(t) include an open interval around one. Sandwiching scaled arguments by nearby totals shows Φ(cw)/Φ(w)→t/t₀ at c=A(t₀)/A(t). Splitting any positive scale into factors near one gives regular variation; the exponent γ is strictly positive by strictness, and A(t) is proportional to t^(−1/γ). Since g(0+)=∞, γ≤1. Consequently g is either −log t (γ=1) or t^(−β), β=1/γ−1>0, after normalization. Only the u↓0 comparison was used.

## The germ's mixed derivative sees every physical jump length

Let L(d)=log(dν(d)) and K(u)=log J'(u) on the germ; the positive continuous derivative exists by the change of variables at a fixed total. On the open region g(r)−g(t)<ε, the same mixed derivative as in Kaczynski's note gives
```
L''(t−r) = g'(t)g'(r) K''(g(r)−g(t))
```
in distributions. One can fix the ratio q=r/t: after smoothing the single-variable distributions, their pairings with compact d-tests are continuous in q locally inside this region. This justifies taking a chosen ratio on any interval where the observation applies.

For the log clock, any one fixed q close enough to one keeps −log q inside the observed interval. Pairing first in d then in q gives L'' proportional to d^(−2) on all d>0. The γ=1 regular variation of Φ sets the logarithmic coefficient to zero, leaving the gamma Lévy density.

For the power clock, the read is
```
L''(d)= C(q)d^(−2β−2) K''(D(q)d^(−β)),
C(q)=β² q^(−β−1)(1−q)^(2β+2),
D(q)=(q^(−β)−1)(1−q)^β.
```
Crucially, **every pair** of ratios q₁,q₂ can be compared, because for sufficiently large d both arguments lie inside (0,ε). In fact with x=D(q₁)d^(−β) this gives the dilation identity for K'' at x and D(q₂)x/D(q₁) whenever both belong to the germ. If K'' vanished there, choosing q near one at any fixed d would force L''=0 on the whole ray and γ=1, a contradiction. Otherwise the dilation factors are positive and multiplicative (their relation can be tested after dilating any nonzero compact piece into the common region). They are smooth because D(q) is a smooth strictly decreasing bijection onto the positive ray. In log coordinates this is a local translation eigenfunction identity, giving K''=a u^η on the germ for some a≠0. Equivalently differentiate the local translation identities at the identity to get the first-order constant-coefficient equation after log change.

Comparing q forces C(q)D(q)^η constant. As q→0 this requires η=−1−1/β; as q→1 it requires η=−2. Thus β=1. For any physical d, choose q close enough to one and read inside the germ; the formula gives L'' proportional to d^(−2) on the whole ray. Integration and the regular-variation index γ=1/2 give the half-stable density. Lévy integrability gives the stated ranges of θ. Finally the usual gamma residual ratio has the fixed Beta(C,1) law, and the half-stable residual kernel under u=1/r−1/t has density proportional to u^(−1/2)exp(−πC²u); the exponential tempering cancels from each conditional residual law. These are full restart laws, proving the converse and the upgrade from the observed germ.

The key point is the two-way scaling: large physical jumps let any two ratio parameters be compared inside the short observed increment interval, and choosing a near-one ratio then carries the result back to every physical jump length. This is an exact rigidity test for the peel model, not an arithmetic absolute-shtuka construction.
