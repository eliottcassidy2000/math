# The unmarked residue profile: strict order and sharp tails

The [unmarked critical law](https://github.com/eliottcassidy2000/math/commit/adadc4df0ebc58e5ce671fb999f94e8dc5a9004c) and our [independent box-factorial-moment derivation](https://github.com/eliottcassidy2000/math/commit/7baab6049dee74903cf59181e8ce49f74c207b34) give the same Poisson–Gaussian profile. This note adds its strict ordering and endpoint asymptotics. Use λ for **modulus divided by effective survivor count in one standard deviation**, the reciprocal of the intensity convention in the first proof. Let
```
 X_λ = λ ∑_(u in Π) φ(u),   Π rate 1/λ,
 F(λ) = E|X_λ−1|/2 = 1−E min(X_λ,1).
```
Then F is strictly increasing, and
```
 F(λ) ~ sqrt(λ)/(2 π^(3/4))                       as λ→0;
 1−F(λ) = 2R/λ + 2Φ̄(R) + O(R²/λ²)             as λ→∞,
 R = sqrt(2 log(λ/sqrt(2π))).
```
In particular the leading high-modulus overlap is 2 sqrt(2 log λ)/λ, not just 1/λ. Here φ is the standard normal density and Φ̄ its upper tail. These are statements about the limiting profile after taking the wheel limit at a fixed ratio; uniform joint-limit error estimates are not implicit.

**Strict order by thinning.** For λ_1<λ_2, thin the denser process of rate 1/λ_1 independently with probability λ_1/λ_2. Then X_(λ_1) is the conditional expectation of the resulting X_(λ_2) given the denser process. Jensen gives convex order, in particular F(λ_1)≤F(λ_2). For strictness consider dense configurations having enough central weight that λ_2 times the sum of finitely many named points exceeds 1; these have positive probability. Conditional thinning can retain all of those points with positive probability. In the opposite direction, given a dense configuration its total tail weight outside a sufficiently large interval is arbitrarily small, so deleting its finitely many interior points forces the thinned sum below 1 with positive probability. The two signs give strict conditional Jensen on a positive-probability set.

**Dense Gaussian regime.** The centered characteristic exponent of (X_λ−1)/√λ is
```
 λ^(-1) ∫ [exp(it √λ φ(x))−1−it √λ φ(x)] dx.
```
Dominated convergence (or a third-moment Taylor bound) yields a centered normal with variance ∫φ²=1/(2√π). The rescaled variables have this exact bounded variance, so the absolute first moments converge. This gives the first asymptotic; it is stronger than just the variance upper bound.

**Sparse regime and the next term.** A point in [−R,R] contributes at least 1 to X_λ; the chance at least one appears there is 1−exp(−2R/λ). Conditional on none there, the exterior sum Y is independent and has mean t=2Φ̄(R), with every jump ≤1. For numbers of sizes at most one, (sum of jumps−1)_+ is at most the sum of pairwise products: use the first two Bonferroni bounds for independent Bernoulli trials of those probabilities, then pass to a limit if needed. For the exterior Poisson process the expectation of that pair sum is t²/2. Thus
```
 1−exp(−2R/λ) + exp(−2R/λ)(t−t²/2)
   ≤ 1−F(λ)
   ≤ 1−exp(−2R/λ) + exp(−2R/λ)t .
```
Since t∼2/(λR), expansion yields the quoted formula. In particular, with R itself kept exact, the next visible term is 2/(λR).

This provides quantitative shape on either side of the critical crossover for the independent-retention wheel only. It supplies no law for actual primes or for the marked residue profile, which is a different Gaussian wrapping problem.
