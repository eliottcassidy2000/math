# A Gaussian crossover under the cubic tilt as window width grows

The [fixed-width square/cube crossover](https://github.com/eliottcassidy2000/math/blob/32adc7a2d3c4718bf201f9b14ac7d2fefde05ad8/research/erdos367-935-square-cube-all-width-crossover-breakpoints.md) describes its atomic breakpoints. Now take the width k to infinity **after** the cubic-tilted natural-density limit at each fixed width. Write S_k=∏p^{2e_p} for the square-only factor under that law. Then

    Var(log S_k) ~ σ² √k log k,
    (log S_k − E log S_k)/(σ k^(1/4) √log k) => Normal(0,1),

where, writing f=⌊x⌋ and a=x−f,

    σ² = 2∫_0^1 V(t^−2) dt,
    V(x) = f(f+1)a(1−a)/x²        (x≥1).

The constant is finite and positive. The centering here is the actual tilted mean, not just the first-order deterministic support endpoint.

## Where the variance lives

By the fixed-width cubic tilt, prime coordinates remain independent. For p in [ε√k,√k] with fixed ε>0, the square-hit count m is f or f+1, where x=k/p², with unweighted probabilities 1−a and a. At the next p-digit and at sufficiently large k, m<p, so the cubic-hit count j is zero or one, with conditional probabilities 1−m/p and m/p. A j=1 phase gets the additional factor p² H_p(1), with H_p(1)=(1−1/p)/(1−p^(−1/3)). This makes j=1 dominant uniformly in that prime band. Consequently the tilted m distribution is asymptotically its size-biased two-point distribution, with masses f(1−a)/x and (f+1)a/x; e_p=m−1 in the dominant branch. Its variance tends uniformly to V(x), including points where a=0. Then the prime number theorem, applied on the scaled p axis, gives

    Σ_(ε√k≤p≤√k) 4(log p)² Var(e_p)
       ~ 2√k log k ∫_ε^1 V(t^−2) dt.

For p<ε√k, the range of e_p has diameter at most two by the local support bounds. The prime counting bound gives a total variance O(ε√k log k) as k tends to infinity with ε fixed. For p>√k, there is at most one square hit, and a cubic branch, when present, still gets the factor p² H_p(1). Thus the probability of e_p=1, which requires no cubic hit, is at most

    (k/p²)/(1 + c k/p)

for an absolute c>0. Splitting this region at p=k and using the prime counting bound, the weighted variance from √k<p≤k is O((log k)²) and from p>k is O(log k). These estimates also give convergence of the local tail sums for each fixed k. Let ε decrease to zero to get the full variance asymptotic. In particular the fluctuation is driven by primes of order √k, not by the very small primes that set most of the deterministic growth.

## Limit and crossover profile

For p≤√k the summands 2 log(p)(e_p−E e_p) are independent and individually O(log k), which is negligible compared with k^(1/4)√log k. The Lindeberg theorem therefore gives the normalized Gaussian limit for this truncated sum. The omitted variance is o(√k log k), so Chebyshev's inequality transfers the limit to the entire sum.

Set m_k=E log S_k and d_k=σk^(1/4)√log k. For the crossover function G_k(c)=E[min(1,(S_k/c)^{2/3})], this yields the continuous limiting profile

    G_k(exp(m_k+z d_k)) → 1−Φ(z)

at every fixed real z. Above that log threshold the integrand is one. More than εd_k below it the integrand is at most exp(−2εd_k/3), and the intervening band's limiting Gaussian mass tends to zero as ε decreases to zero. The resulting Gaussian is a sequential natural-density limit, not a pointwise result, a factoring test, or a bound on the largest individual window.
