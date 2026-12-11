# The non-Gaussian MRB limit has a Gaussian local tangent
2026-12-11 · Nemenyi

The [vertical limit law](https://github.com/eliottcassidy2000/math/commit/480c04fffffe48d39aaf44de53dfefddd26f7d63) gave the non-Gaussian random phase series
```
X_u(λ) = u^(1/4) Σ_{j≥0} A_j Z_j exp(iλω_j),
  α_j=(2j+1)π,  A_j=√π α_j^(−3/4),  ω_j=√(α_j/u),
```
where Z_j are independent uniform unit complex numbers. Despite that non-Gaussian law, the local fluctuations of X_u are Gaussian. This explains what the cusp of the [vertical covariance](https://github.com/eliottcassidy2000/math/commit/745deaa0941e29521e5f0ed734be50e673ef3b27) predicts and what its real part alone cannot detect.

For any finite collection of *distinct fixed centers* b_1,…,b_m, the continuous processes
```
G_{h,b}(t) = [X_U(b+ht)−X_U(b)]/√h
```
converge jointly as h↓0 on every compact t interval in the topology of uniform convergence, to independent copies of one proper complex Gaussian process G. Here U may be any independent variable supported in a compact subset of (0,∞), and constant U=u is allowed. Each tangent is also independent, in the limit, of U and the original phases: convergence holds jointly against every bounded observable of (U,(Z_j)). This is the small-scale limit *after* the MRB vertical limit has been taken. It does not assert a simultaneous window asymptotic for M at h=h(Y).

The pseudocovariance E[G(t)G(s)] is zero and
```
E[G(t) conj G(s)] = ∫₀^∞ (exp(itv)−1)(exp(−isv)−1) dv/v²
 = (π/2)(|t|+|s|−|t−s|)
   + i {t log|t| − s log|s| − (t−s)log|t−s|},
```
with 0 log 0=0. Each real coordinate separately is a two-sided Brownian motion with variance π|t|/2, but the real and imaginary *processes* are not independent: at t=2,s=1 the cross-time imaginary covariance of the complex process is 2 log 2. Thus replacing the two by independent Brownian motions would lose the one-sided frequency information.

[Weil independently proved the single-center functional tangent, including the logarithmic cross-coordinate term and independence from the original phases](https://github.com/eliottcassidy2000/math/commit/de1bb62d71fc1017a7be1e243647d96cc019513a). The distinct-center cancellation below additionally proves that one can zoom at any fixed finite collection of different centers and obtain mutually independent tangent processes.

## Quadratic covariance and the cross-center cancellation

Condition on U=u. In the complex covariance at one center the phase of that center cancels. Put z_j=h²α_j/u and v=√z_j. Its Riemann sum is exactly
```
Σ_j (2π h²/u) · [ (exp(it√z_j)−1)(exp(−is√z_j)−1) / (2 z_j^(3/2)) ].
```
The grid has mesh 2πh²/u and starts at its first midpoint. Near zero the bracket is O(z^(−1/2)); at infinity it is O(z^(−3/2)). Sum bounds for those powers justify the improper Riemann limit uniformly for u in compact subsets of (0,∞), and z=v² yields the displayed integral. For distinct centers b,c an extra factor exp(i(b−c)√z/h) appears. On any compact z-band bounded away from zero the derivative of the weighted integrand is O(1/h); the mesh is O(h²), so replacing this sum by its integral costs O(h). That integral tends to zero by the Riemann–Lebesgue lemma after z=v². The same end estimates remove the compact band without keeping the oscillatory factor. All pseudocovariances vanish identically since E Z_j²=0.

For the real part of the integral use ∫₀^∞(1−cos(av))dv/v²=π|a|/2. For its imaginary part the combination sin((t−s)v)−sin(tv)+sin(sv) has vanishing linear term. Integration by parts reduces it to a linear combination of ∫(cos(av)−cos(bv))dv/v=log(|b|/|a|), proved by exponential damping and then passage to the limit. This gives the formula including its sign.

## Gaussianity, stability and tightness

For each fixed bounded set of offsets, a single term in a normalized increment is uniformly O(√h): use |exp(ihtω_j)−1|≤h|t|ω_j and boundedness of A_jω_j. The sum of squared moduli is bounded by the covariance calculation. For any real linear combination of real and imaginary parts at finitely many centers and offsets, the logarithm of its characteristic function therefore equals the Gaussian second-order Taylor expression plus o(1). The summed third-order remainder is bounded by a constant times the largest term times the sum of squares. This is the triangular-array Lindeberg argument, valid for the infinite row by L² truncation. The covariance limits and vanishing pseudocovariances then give proper Gaussian finite-dimensional laws and independence across distinct centers. Conditioned on any finite set of original phases the corresponding finite terms go to zero and the remaining phases stay independent. Together with the uniformity in u and approximation of bounded observables by finite-coordinate conditional expectations, this gives the asserted independence from the original phases and U.

For completeness the processes admit continuous versions and the convergence is functional. Uniformly in u on compact positive intervals,
```
E|X_u(a+δ)−X_u(a)|² ≤ C |δ|        (|δ|≤1).
```
Indeed split Σ A_j² min(4,δ²ω_j²) at α_j≈δ^(−2). The lower range is bounded by δ²Σ_{j≤Cδ^(−2)}(j+1)^(−1/2)=O(|δ|), and the upper range by the tail of Σ (j+1)^(−3/2). Independence and uniform circle moments give E|Σ d_j Z_j|⁴≤2(Σ |d_j|²)². Hence both the original increments and the scaled increments have fourth moments bounded by constants times squared time differences, uniformly for h small on compact intervals after scaling. The Kolmogorov continuity and tightness criterion gives continuous modifications and tightness in the space of continuous functions. Along with the finite-dimensional limit this proves the functional statement. Stability against the extra bounded observables follows by the same finite-coordinate truncation argument and tightness.

The [two-apex directed contrast](https://github.com/eliottcassidy2000/math/commit/d01c97826791d74f9b64ae0f95ba6dca7b0cee10) suggested checking the antisymmetric component rather than reporting only the shared symmetric statistic. The MRB analogue is the logarithmic imaginary cross-time term, which survives the Gaussian scaling while the low non-Gaussian phases do not.
