# All many-wall limits of the scalar Artin rounding surcharge

The [variance and Gaussian criterion](https://github.com/eliottcassidy2000/math/blob/420f292e35608c67af421c1bcb4b77702e95f441/research/ramanujan-artin-wall-surcharge-exact-variance-and-gaussian-criterion.md) reduces the standardized projected-cube surcharge to a weighted independent sum. This gives a full limit classification: **each macroscopic reciprocal mass leaves one centered square of a uniform variable; all remaining variance is Gaussian.**

Let the number of strips m tend to infinity. Set `w_i=1/L_i` and sort
`a_(m,i)=w_i/(Σ w_j²)^(1/2)`
in decreasing order, with zero padding. Along any subsequence where each fixed coordinate converges to a_i, the standardized surcharge converges in law to

`Σ_(i≥1) a_i X_i + sqrt(1−Σ_(i≥1) a_i²) G`,

where X_i are independent copies of `sqrt(180)(U²−1/12)` with U uniform on [−1/2,1/2], and G is an independent standard Gaussian. The sum converges in L². Every subsequential limit is of this form, and every nonnegative decreasing profile with squared sum ≤1 is realizable by positive segment masses. In particular one short strip can coexist with a genuinely Gaussian residual, not only dominate the whole law.

## Proof

The cited L² coupling makes the centered projection error negligible on the scale ( (Σ w_i²)^{1/2} ), uniformly over the positive masses. Thus it suffices to treat the variance-one sum of a_(m,i)X_i. Every array of sorted weights has a coordinatewise convergent subsequence by compactness, with Σa_i²≤1 by Fatou.

Fix K. The first K summands converge jointly to their fixed-weight counterparts. For the tail, expansion of the characteristic function of the centered bounded variance-one X gives
`log E exp(it a X) = −t²a²/2 + O_t(|a|³)`
for small a. The sum of the tail errors is at most `O_t(a_(m,K+1))` because its squared weights sum to at most one. First take m→∞ for fixed sufficiently large K; the remaining variance tends to 1−Σ_(i≤K)a_i². Then take K→∞. The error tends to zero since a_(K+1)→0, giving the displayed law by characteristic functions and the L² convergence of its infinite sum. If the original standardized law already converges, any coordinatewise convergent subsubsequence identifies it this way.

For attainability, take longer and longer finite prefixes of the desired profile and fill the missing squared weight with increasingly many equal positive weights tending to zero. If a prefix already has total squared weight one, shrink it by a factor tending to one before filling. Sort and, if needed, add arbitrarily small positive perturbations; this does not change the coordinatewise limits. Any positive weight vector is realized, up to one global factor, by taking masses proportional to the reciprocals of its weights. Tiny generic perturbations of the masses can enforce the [rational-independence condition](https://github.com/eliottcassidy2000/math/blob/68af9a43519dd89dfba6f79414a26fb109921ed4/research/hardy-artin-mandatory-wall-rounding-limiting-law.md) separately in each dimension.

For example, take one reciprocal mass proportional to θ√m and all others proportional to 1 (with θ fixed). After the common mass renormalization the limit is `(θ X+G)/sqrt(1+θ²)`. The all-zero profile is exactly the Gaussian criterion; a profile with just a₁=1 gives the single-square limit.

These are limits of scalar Voronoi laws. When interpreted using integer bin counts, the count-to-infinity equidistribution limit is taken first in each dimension. No joint limit with the arithmetic parameters, or modification of the Lean bins, is asserted.
