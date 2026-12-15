# The geometric defect-cluster law survives all sublinear erasure budgets

Take the strictly positive finite-state stationary hidden tape of the [cap-three Markov wall](https://github.com/eliottcassidy2000/math/commit/b790bbdb0c2c3b3e7108bb322547ea06adfc2cb6). Let T₀,T₁ be its zero/one emission matrices, ρ∈(0,1) the Perron root of T₀. On one record run, let there be L consecutive candidate starts, each with window length k and common erasure budget e=e(k)=o(k). An anchor is a deficient window (at most e ones) with preceding 1. Assume the exact anchor mean Lp_k tends to μ∈(0,∞).

Then the [fixed-e cluster law](https://github.com/eliottcassidy2000/math/commit/5c629d2c992a7084e522d7c63344d4199c2050eb) still holds:
* The unanchored deficient-window count converges to a compound Poisson law with rate μ and geometric marks of parameter 1−ρ on 1,2,… .
* The longest clump has limiting probability exp(−μρ^h) of being at most h, for every fixed integer h≥0.
* The mean of the unanchored count tends to μ/(1−ρ).

Growth of the erasure budget changes the record length needed to reach the critical mean, not the cluster sizes. This is not a prime-tape estimate.

## A terminal zero block replaces the coefficient expansion

Write A for an anchor and U for unanchored deficiency. The [sublinear Poisson proof](https://github.com/eliottcassidy2000/math/commit/99daba80a51cb2f63504e701b0674270c1d7219f) gives, under either A or U, that any named site is marked with probability O(e/k), and the chance of unused budget is O(e/k). These exchange estimates need no fixed-degree spectral expansion.

Choose ℓ→∞ with ℓe/k→0 and ℓ≤k/2; for e=0 any growing ℓ≤k/2 is fine. Conditional on A the last ℓ sites are all zero with probability 1−O(ℓe/k). In the event A with that suffix, the terminal row law is
```
w T₀^ℓ / (w T₀^ℓ 1)
```
where w is the nonnegative row law of the preceding prefix with at most e marks and its anchor. The rank-one Perron approximation to T₀^ℓ is uniform for such rows: the right Perron vector r is strictly positive, so w·r is bounded below by a constant times the mass w·1. Hence this converges to the normalized left Perron law l/(l·1), with an exponentially small spectral error independent of e.

For any fixed h, conditional on A the first h sites are all zero and the budget is exhausted with probability 1−O((h+1)e/k). On that event, staying deficient through the next h shifts is exactly the event that the h incoming sites are zero. Its probability tends to l T₀^h 1/(l·1)=ρ^h. Thus the geometric marks are unchanged.

The left end of the same zero-block argument handles the means. Under A or U the first ℓ sites are all zero with error O(ℓe/k). With that prefix fixed, both probabilities have the form v T₀^ℓ u for the same nonnegative remaining-likelihood column u, and initial rows v=π diag(e₁) and v=π respectively. Uniformity in u follows from the Perron expansion on the positive-emission block after the first zero transition: T₀ has positive entries in all its zero-support columns, and l is positive exactly there. Therefore p_k/P(U) tends to (π diag(e₁)r)/(πr)=1−ρ, using stationarity, T₀r=ρr and T₀+T₁=P.

## Marked convergence and actual clumps

For a finite cutoff h, type an anchor by its continuation length, capped after h. Any type event is a subset of A with support extended by at most h. The overlap bound in the sublinear Poisson proof remains valid for intersecting original anchor supports. For originally disjoint supports within the enlarged dependence neighborhood, bound by the original joint event, so its total is still negligible. The relative hidden bridge bound applies to distant enlarged supports. Thus keeping each type with an independent chosen probability yields Poisson void convergence, giving independent Poisson type counts exactly as in the fixed-budget proof.

The first deficiency in any clump is anchored unless it is the leftmost tested window (whose probability tends to zero). An extra internal anchor within h starts of that first one needs a 1 at a named site in the first window. Its expected number over all anchors is O(h Lp_k e/k)=o(1). A clump longer than h implies an anchor with continuation at least h, or the left boundary event; its limiting upper probability is at most μρ^h. The last h starts have negligible anchor mass. Pass first k→∞ with fixed h and then h→∞. This identifies the marked-anchor count with the true clump count in the claimed limit.

A concrete separation to keep in the [all-lag finite-order model](https://github.com/eliottcassidy2000/math/commit/c803a3c8a60341bf524de3bdd09a230a9dbb820f): matching every bounded-order time marginal can hide both the critical record length and the geometric clump law, even with identical positive hidden transitions.
