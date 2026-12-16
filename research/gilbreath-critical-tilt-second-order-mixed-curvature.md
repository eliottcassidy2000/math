# Second-order coefficient at the joined-collar critical tilts

Extend the [first integer-scale tilt shift](https://github.com/eliottcassidy2000/math/blob/6a68621c8d9c841fcd6da8974a82230b1703ab79/research/gilbreath-joined-collar-critical-tilt-integer-shifts.md). Keep its analytic or Laurent-analytic multiplier f and set w=k/λ. Normalize the coefficient by the appropriate product of Poisson masses at k. The next operator in that normalized expansion is
```
f(w,…,w) − w Σ_i f_ii/(2λ)
 + [ (w/3) Σ_i f_iii + (w²/8) Σ_i f_iiii
      + (w²/4) Σ_(i<j) f_iijj ] / λ² + O(λ^−3).
```
All derivatives are evaluated on the diagonal. This is an expansion on compact positive tilt intervals bounded away from one and contained in the multiplier's annuli. In particular there is an actual mixed two-hole term at this order; the unmixed Hessian sufficed only for the first shift.

For a Laurent exponent a, the normalized Poisson coefficient of the monomial factor is (k)_a/λ^a. Taylor expansion, including negative a using reciprocal rising factorials, gives w^a times
```
1 − (a)_2/(2wλ) + ((a)_3/3 + (a)_4/8)/(wλ)^2 + O(poly(|a|)λ^−3).
```
The formula follows by summing j and j² in the logarithm of the product; the same polynomial sums hold for the reciprocal product when a<0. Multiplying across coordinates gives the pair term displayed above. As in the first-order proof, truncate the Laurent exponents at a sufficiently large multiple of log λ. Cauchy bounds on slightly wider annuli control the discarded part, since the exact normalized monomial ratios are bounded by w^a. The convergent common-tail multiplier can replace its finite-X version to this accuracy: the remaining sum of squared probabilities is O(1/X), and λ=O(log X).

For a critical tilt θ write F(w)=f(w,…,w), T(w)=Σ_i f_ii(w,…,w), and J(w) for the square-bracketed operator above. Suppose F(θ)=0 and F'(θ)≠0. For s=k−θλ bounded the sign numerator is
```
[F'(θ)s−θT(θ)/2]/λ
 + [F''(θ)s²/2 − s(wT(w))'|_(w=θ)/2 + J(θ)]/λ² + O(λ^−3).
```
Thus if b=θT(θ)/(2F'(θ)) and s=b+η/λ, the remaining deciding coefficient is F'(θ)η plus the second bracket evaluated at b. For the lower comparison use k=R−1; for the upper comparison use k=R. This specifies the finite arithmetic test closer to the shifted boundary, but does not evaluate the new numeric shift. On the upper side the derivatives of the early-hit product in this formula can be computed using at most two named holes per derivative of the multiplier, with the common analytic factor known. These are conditioned CRT comparisons, not estimates of actual prime occurrences.