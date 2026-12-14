# The exact exterior-pair constant in the sparse Poisson residue profile

The [sparse overlap correction](https://github.com/eliottcassidy2000/math/blob/62dcde80d7124d90276edf1d6e3b54eb3432fbee/research/gilbreath_poisson_residue_profile_monotonic_and_second_order.md) bounded the clipping error from Gaussian lifts outside the single-hit region. Here is its leading constant. Let φ be the standard normal density, φ(r)=λ, η=2λ/r, and t=2 barΦ(r). In the Poisson model profile F(λ), as λ goes to zero,
```
1−F(λ) = 1−exp(−2λr)
       + exp(−2λr) [t − (1−π²/12) η² + o(η²)].
```
Keeping the central Poisson event exact matters: its own collision correction is much larger than this exterior-pair correction. No finite-rank or actual-prime assertion is made.

## Isolate overlaps below the single-hit threshold

Condition on no Poisson sites in [−r,r]; the exterior Poisson process is unchanged. For an exterior point x change to y=r(|x|−r)≥0 and combine the two sides. The resulting process on [0,∞) has exactly rate η, and a point contributes weight
```
w_r(y)=φ(r+y/r)/λ = exp(−y−y²/(2r²)).
```
The total exterior weight T has expectation t. Its clipped overlap is t−E[(T−1)_+]. Truncate to [0,H] for some fixed H and call its weight A; write B for the independent tail. The deterministic inequality
```
0 ≤ (A+B−1)_+−(A−1)_+ ≤ AB + (B−1)_+
```
holds for nonnegative A,B. If either is at least one, the bound follows by separating the already-excess part; if both are at most one it follows from A+B−1≤AB. By the exterior pair bound, E[(B−1)_+]≤(E B)²/2, since every tail weight is at most one. Also E B≤η e^(−H) and E A≤η, so the error caused by this cutoff is O(η² e^(−H)), uniformly in r.

## Two points determine the limiting loss

On [0,H], zero or one point incurs no clipping. The chance of exactly two points is exp(−ηH)(ηH)²/2. Three or more contribute O_H(η³) in expectation, since weights are bounded by one. Conditional on two points they are iid uniform on [0,H], and their weights converge uniformly to e^(−y) there as r increases. Consequently the truncated loss divided by η² converges to one half the double integral of (e^(−u)+e^(−v)−1)_+ over [0,H]². Let H increase after the λ limit; the tail estimate justifies the full integral. Changing variables to a=e^(−u), b=e^(−v) yields
```
∫_0^1 ∫_(1−a)^1 (a+b−1) db da/(a b)
 = ∫_0^1 [1+(1−a)log(1−a)/a] da
 = 2−π²/6.
```
Half this value gives 1−π²/12. Restore the central-hit event and its probability to obtain the formula. This distinguishes a single large lift, small exterior mass, and the first genuine collision of two subunit lifts.

## The first geometric correction to this pair constant

The parallel [two-lift calculation](https://github.com/eliottcassidy2000/math/commit/721b5a705836f66b2381251310300ef13a7c6f04) agrees at leading order. The Gaussian curvature of the exterior weights gives a further term:
```
E[(T−1)_+]
 = η² [ 1−π²/12 − (3−ζ(2)−ζ(3))/r² + o(r^(−2)) ].
```
Take the earlier cutoff H=5 log r. The clipping error from points beyond H is O(η²e^(−H)), and the three-or-more term is O((ηH)^3), since it is bounded by the expected point count restricted to counts at least three. The error from replacing exp(−ηH) by one in the pair term is also negligible at order η²/r². Thus the loss is η²/2 times the exact pair integral with weights w_r, up to o(η²/r²).

Put ε=1/r². Since w_r(y)=e^(−y) exp(−ε y²/2), the pair integrand has derivative at ε=0, except on a null boundary, equal to
```
−(u² e^(−u)+v² e^(−v))/2 · 1{e^(−u)+e^(−v)>1}.
```
This same nonnegative magnitude dominates the difference quotient by the Lipschitz property of the positive part and monotonicity of the weights. It is integrable: the section length for fixed u is −log(1−e^(−u)). The derivative of the integral is therefore
```
∫_0^∞ u² e^(−u) log(1−e^(−u)) du
 = −2 Σ_(k≥1) 1/[k(k+1)^3]
 = −2(3−ζ(2)−ζ(3)).
```
Multiplication by η²/2 gives the correction above. It is separate from the full exterior mean t: ζ(3) enters through curvature of **clipping**, not through the mass of an individual surviving lift.
