# Small quantile squares recognize the full Poisson peel law

**Proved.** For a drift-free Poisson jump field with positive continuous Lévy and total densities and finite positive total, let Rᵤ(t) be the residual r at the lower u-quantile of the removed mass t−r. Suppose for some δ>0 and one sequence vⱼ↓0 in (0,δ) that
$$
R_u(R_v(t))=R_v(R_u(t))\qquad (0<u<\delta,\ v\in\{v_j:j\ge1\})
$$
for every t>0 (a dense set of t and u suffices, with the same sequence). Then the entire peel law is gamma-log or half-stable reciprocal, and **all** quantile squares close, including those outside the tested range. No squares between general u’s are required. Neither the clock nor its differentiability is part of the test. This combines the idea of [Hardy's unmarked quantile-square test](https://github.com/eliottcassidy2000/math/commit/cdcb0de6a8b35a875f1ce55bc0369ed59949c1ac) with [short-window rigidity](https://github.com/eliottcassidy2000/math/commit/bae950d4fdd957c6afa1e4f2a8820732be882d95), also proved independently and extended [by Heraclitus](https://github.com/eliottcassidy2000/math/commit/d2184377d62021053b7a9910b36a01fc8f6fffc0).

## 1. Local commutation already gives a common coordinate

The argument in this section works for any positive continuous full-support residual kernel whose conditional laws vary weakly continuously. In the Poisson case, normalized density convergence away from the moving endpoint gives L¹ convergence by Scheffé. Strict monotonicity and continuity of the conditional CDF give joint continuity of its quantiles. For every t the map u↦Rᵤ(t) strictly decreases, and Rᵤ(t)→t as u→0.

First all tested maps Rᵤ increase strictly in t, even though this was not assumed of the kernel. Fix t₋<t₊ and iterate Sⱼ=R_(vⱼ) on t₊ until the first point xⱼ at or below t₋. Every iteration tends to zero, since a positive limit would be a fixed point. The last step shrinks uniformly to zero on [t₋,t₊] by joint continuity at v=0, so xⱼ→t₋. Commutation gives Rᵤ(xⱼ)≤Rᵤ(t₊), hence Rᵤ(t₋)≤Rᵤ(t₊). There is no flat interval: pick t in its interior and j large enough that Sⱼ(t) remains in the interval. Then the flat value Rᵤ(Sⱼ(t))=Rᵤ(t) would be strictly greater than Sⱼ(Rᵤ(t)), contradicting commutation.

Use R=S₁ and choose a reference b>0. Define a continuous strictly decreasing coordinate A on [R(b),b] with endpoint values 1 and 0. Extend to all t by A(R(t))=A(t)+1: iterate until t first falls below b when t>b, or use the forward translates of the fundamental interval when t<R(b). The matching endpoint values give a continuous strictly decreasing function with range (ℓ,∞), where ℓ may be −∞. Every transformed map Fᵤ=A∘Rᵤ∘A⁻¹ is strictly increasing, satisfies Fᵤ(x)>x, and commutes with x↦x+1. Extend each Fᵤ to an increasing homeomorphism of ℝ by Fᵤ(x)=Fᵤ(x+n)−n for sufficiently large integers n. The extensions preserve the assumed commutations. In particular the sequence maps descend to commuting orientation-preserving circle homeomorphisms, and F_(vⱼ)→id uniformly on the circle (uniformly for the lifts on a compact fundamental interval inside the original ray).

Every orbit under the sequence maps is dense on the circle. Indeed each lifted F_(vⱼ) moves every point strictly forward, with a positive minimum step by periodicity. Its iterates cross any prescribed lift beyond the starting point, and the maximum overshoot tends to zero with j. There is also a common invariant probability μ: for any finite set of commuting generators average any probability over their power box [0,N−1]ᵏ. Applying one generator changes only two opposite faces, so every weak subsequential limit is invariant under the finite set. Compactness of probabilities and the finite intersection property yield a probability fixed by the entire sequence. Dense orbits force full support and rule out atoms (an atom would have the same positive mass at infinitely many points).

The lift H of the cumulative mass of oriented arcs is strictly increasing and continuous, with H(x+1)=H(x)+1. Invariance gives H(F_(vⱼ)(y))−H(F_(vⱼ)(x))=H(y)−H(x), first on short arcs and then on the line by subdivision. Thus the sequence maps become translations by positive shifts tending to zero. Every other conjugate H∘Fᵤ∘H⁻¹ commutes with those translations and their inverses. Its displacement therefore has periods generating a dense subgroup of ℝ and is constant by continuity. Consequently g=H∘A is decreasing and g(Rᵤ(t))−g(t)=c(u) is independent of t for every u<δ.

## 2. The Poisson kernel promotes local quantile agreement to global rigidity

The values c(u) strictly increase continuously from zero by evaluating at any fixed total. Pick ε=c(u₀)>0 for u₀∈(0,δ). The conditional CDF of g(r)−g(t) on (0,ε) is exactly c⁻¹, by strict monotonicity of the quantiles. Short-window rigidity now gives the two Poisson models and their full laws. Conversely those models translate in their clocks and so pass all squares.

The special kernel matters. For a non-Poisson example let
$$
R_u(t)=\frac{(1-u)t}{1+(u-1/2)_+t},\qquad 0<u<1 .
$$
For each t this is a continuous, strictly decreasing quantile chart from t to zero (the residual density is piecewise smooth, with a possible corner at u=1/2; replacing the positive part by its square makes the density continuous). Those maps with u<1/2 commute, being scalar multiplications. But at t=1, u=1/4,v=3/4 the two orders give 3/20 and 3/19; with the squared positive part the orders give 3/17 and 12/67, respectively. Thus small squares recover a common *local* coordinate by an ordered action; promotion to a full law uses the Poisson physical-jump kernel, not circle dynamics alone.
