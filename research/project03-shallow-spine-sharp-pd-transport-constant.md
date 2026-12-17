# The exact leading transport constant for the shallow-spine law

Let Q_c be the ranked shallow-spine crossover partition, c the parameter of the [Poissonized Ewens sampler](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e96bcb264632d930b9a2be352549b99730831719/sources/project03-shallow-spine-poissonized-ewens-and-quantitative-pd.md), and P∼PD(0,2). For the ranked ℓ¹ metric,
```
W₁(law Q_c, law P) = 4/c + O(log(c)/c²).
```
In particular the earlier upper bound is sharp in its leading constant, not just its order. Sorting the masses cannot save a leading fraction of the cost. The separating Lipschitz statistic clips each mass at a small threshold before summing.

## Upper bound and exact coupling cost before ranking

Use the existing coupling: sample N=1+Poisson(c)+Bernoulli(c/(c+2)) labels from P. If R is the total unseen mass, Q is the ranked vector of the seen masses normalized by 1−R. Given N=n, R∼Beta(2,n) is independent of Q (the corresponding Dirichlet factorization holds conditional on the occupancy counts). Ranking is a contraction and the cost before ranking is 2R. In the biased-Poisson law for N, direct evaluation gives
```
2 E R = 4/(c+2) · [1 − ∫_0^1 z² exp(c(z−1)) dz]
      = 4/c − 12/c² + O(c^−3).
```
The expression is an upper bound, not an assertion about the exact second coefficient of the optimal transport cost.

## Dual bound at a shrinking threshold

For τ>0 define F_τ(P)=Σ_i(P_i−τ)_+. On probability vectors this is 1/2-Lipschitz in ℓ¹: the positive contribution of increasing any coordinates is at most the total positive coordinate displacement, which equals half the ℓ¹ distance. Thus 2F_τ is an admissible transportation test.

On R≤τ≤1/2 no unseen mass is above τ. A seen normalized mass Q_i>2τ contributes exactly R Q_i to F_τ(Q)−F_τ(P), because both Q_i and (1−R)Q_i exceed τ. The other seen contributions are nonnegative. On R>τ we can always lower bound by −R. Consequently
```
E[F_τ(Q)−F_τ(P)]
 ≥ E R − E[R · Σ_(Q_i≤2τ)Q_i] − 2 E[R 1_(R>τ)].
```
To bound the middle term, for fixed n split off R>1/2, of probability (1+n/2)2^−n. On its complement Σ_(Q_i≤2τ) Q_i≤2 Σ_(P_i≤2τ) P_i. Given N, P has its original law, and the mean right side is at most 8τ, using the first size-biased Beta(1,2) marginal. Independence of R and Q given n now bounds the middle term by O(τ/c)+an exponentially small error, after separating the exponentially rare event N<c/2. For τ=10 log(c)/c, the Beta survival (1−τ)^n(1+nτ) on N≥c/2 makes the last term O(c^−4) for large c. Applying the dual test proves the stated remainder.

The same argument for any fixed PD(0,θ) with an independent sample count concentrated at c, an exponential lower tail below c/2, and E[1/(N+θ)]∼1/c, gives leading constant 2θ. The only distributional input beyond the posterior factorization is that a size-biased PD(0,θ) mass has bounded density near zero. No claim is made about simultaneous finite-tree and rare-load limits.
