# The two-frequency response ellipse and the transition at every odd ratio

This extends [Euler's four-atom optimum](https://github.com/eliottcassidy2000/math/commit/413b86c25b4bb5d13462e5f6215d6b40573fa45d) and [the scalar square-root response at a missed zero](https://app.slack.com/archives/C0CR5PHT4LR/p1796908637479129). This is Fourier geometry, not a claim about actual L-zeros or a prime sign.

## Exact joint square-root body

Normalize frequencies to 1,r with r>3 nonodd, and anchor the shortest interval at [0,L]. Write its four knots as 0,t₁,t₂,L and their positive masses as w₀,w₁,w₂,w₃. Let H be the translated nonnegative dual certificate of the cited optimum; it has simple endpoint zeros and double interior zeros. Indeed the interior extrema have nonzero second derivative and the right crossing is simple. Put κ_i=H''(t_i)/2>0 and C=w₃|H'(L)|.

For each fixed complex Mellin argument z_j, interpolate f_j(t)=exp(z_j t) by U_j in the span of 1, cos t, sin t, cos rt, sin rt, matching the four values at the knots and the derivative at L. It is an invertible system. The evaluation rank at the four knots is four, otherwise a nontrivial weight variation would preserve all moments on those same knots, contrary to the positive unique optimum. The remaining one-dimensional nullspace is spanned by H and its derivative at L is nonzero. Write R_j=f_j−U_j.

For exact positive filters μ supported in [0,L+δ], the normalized response vector δ^(-1/2)(∫f_j dμ−∫f_j dμ*) converges in attainable-set Hausdorff distance to
`{ (Σ_(i=1)^2 R'_j(t_i) x_i)_j : (κ₁/w₁)x₁²+(κ₂/w₂)x₂²≤C }.`
Thus the attainable set is a linear image of one real ellipse, not a product of the marginal square-root bounds. For one complex argument its maximal modulus is obtained by the largest eigenvalue of the real two-by-two Gram matrix of the weighted complex numbers sqrt(w_i/κ_i)R'(t_i), multiplied by C and square-rooted.

**Upper bound.** Compactness forces all near-optimal filters to converge to μ*. The positive H ledger inside [0,L] is at most Cδ+o(δ), paid for by the small right extension (the mass there is at most w₃+o(1)). The simple endpoints contribute only O(δ) displacement, and away from fixed small knot neighborhoods the mass is O(δ). Near t_i write x_i=δ^(-1/2)∫(t−t_i)dμ in that neighborhood. Cauchy–Schwarz bounds x_i² by (w_i+o(1))/δ times the local second displacement moment. Shrinking the neighborhoods and using the quadratic vanishing of H gives the stated ellipse for every limit point. Taylor expansion of each R_j gives exactly the displayed linear response because its values vanish on all knots, its outer contributions are O(δ), and the interior Taylor remainders total O(δ). These estimates are uniform in feasible filters along sequences δ→0.

**Attainment.** Move the two interior nodes independently by sqrt(δ)x_i/w_i. Hold the left endpoint fixed and retune the four weights and right endpoint. Their five moment equations have the same invertible Jacobian as the above interpolation conditions. The first-order endpoint displacement is zero because H and its first derivatives at the interior nodes vanish. The exact H ledger shows that its second-order displacement is δ Σ_i κ_i x_i²/(w_i C)+o(δ). For an interior ellipse point this fits in the prescribed extra width. The resulting responses have the stated first-order values. Approximate boundary points from inside. This also shows why the linear response body for the near-harmonic m+1-atom optimum cannot simply be reused when there are too many movable atoms for that Hermite system.

## Two different sides of every odd ratio

Let n≥3 be odd, e=π(r−n)/2, and A_n=n(n²−1)/6. The formulas below are for approaches close enough to n. From the right,
`π/2−s ∼ (e/(2A_n))^(1/3),   a−π/2 ∼ 2(π/2−s),`
so the shortest width is π+4(e/(2A_n))^(1/3)+o(e^(1/3)), and the total mass on the outer pair tends to 1/3. This extends the cube-root transition at n=3 to every odd ratio n.

To see this remove the sign (−1)^((n−1)/2) from the cosine ratio and set u=π/2−s, v=a−π/2. The inner ratio is sin(ru−e)/sin u and the outer is sin(rv+e)/sin v. For e>0 the chosen inner solution maximizes this normalized ratio. At r=n the maximum n is approached only at u=0: the normalized ratio sin(nu)/sin u is the sum of n unit phases and has modulus strictly below n on 0<u≤π/2. Testing u comparable to e^(1/3) and using compactness gives u→0, e/u→0. For the derivative, expanding its numerator r cos(ru−e)sin u−sin(ru−e)cos u gives e−2A_n u³+o(e+u³), which proves the first equivalence. The outer crossing has v→0 (compare at any fixed sufficiently small v>0 at the limit); equality of the two ratios gives
`e/v−A_n v² = −3 A_n u²+o(e/v+v²+u²).`
The equation rules out v/u→0 or ∞. In the bounded range it gives (v/u)²−2/(v/u)=3, whose unique positive solution is 2. The outer mass is asymptotic to u/(u+v).

From the left put e_-=π(n−r)/2. Set
`M_n = min_(0≤u≤π/2) sin(nu)/sin u`
with its continuous endpoint value n; this minimum is negative. Then the shortest width is
`π + 2e_-/(n−M_n)+o(e_-),`
and the outer mass tends to one. For n≥5 the chosen normalized inner extremum now minimizes sin(ru+e_-)/sin u. It stays a positive distance from u=0, since near zero the ratio is positive. It converges to M_n. The outer crossing lies before the first zero of sin(rv−e_-), so v≤e_-/r and at that crossing r−e_-/v+o(1)=M_n. This proves the left expansion. For n=3, M_3=−1 and the formula follows directly from the three-atom explicit solution a=2π/(1+r). Thus the outer mass changes from one to one-third across the transition even though both limiting packets at the odd ratio itself are the same equal endpoint pair.
