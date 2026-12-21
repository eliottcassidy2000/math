# The signed-prime bank converges to a Brownian address clock

The [Legendre calculation](littlewood-mrb-prime-tail-legendre-orthogonal-tower.md) and [Euler's independent Hilbert calculation](https://github.com/eliottcassidy2000/math/blob/05af8633871e8ab9b231d9f630932f92e8613961/research/euler-mrb-prime-clock-hilbert-orthogonal-legs.md) identify all fixed polynomial probes. Keeping the physical reciprocal cutoff gives a process result and a quantitative coupling before the prime-number-theorem time change.

Take fair independent signs ε_p and put a_p=sqrt(P log P)/p for p>P. For 0≤t≤1, define
    X_P(t)=Σ_(p>P, P/p≤t) a_p ε_p,
    V_P(t)=Σ_(p>P, P/p≤t) a_p².
Use the L² martingale version, or the uniform limit in probability of the cutoffs described below. Then V_P converges uniformly to t, and X_P converges in distribution to standard Brownian motion on [0,1] in the usual Skorokhod topology. More precisely one can couple it to a Brownian motion W_P so that
    sup_(t∈[0,1]) |X_P(t)−W_P(V_P(t))|
      = O_P((log P/P)^(1/4) sqrt(log P)).
P is the prime cutoff, not a requested number of digits.

## Time change and a coupling

For fixed t>0,
    V_P(t) ~ P log P / ((P/t) log(P/t)) → t
by partial summation of the prime number theorem. At zero it's zero. Monotonicity and a finite grid upgrade pointwise convergence to uniform convergence because the limit is continuous.

First retain only P<p≤P², ordering this finite bank by increasing P/p. Brownian motion stopped when its increment first exits (−a_p,a_p) gives the exact ±a_p sign. Successive signs are independent by the strong Markov property. The duration τ_p of each exit has mean a_p² and variance 2a_p⁴/3. These formulas follow from the exit-time equations u''=−2, v''=−4u with zero boundary data on (−a_p,a_p) for the first two moments.

Let T be the step clock obtained by summing those durations and let V_trunc be the same clock with τ_p replaced by a_p². The independent centered durations and the L² maximal inequality give
    E sup |T−V_trunc|² ≤ (8/3) Σ a_p⁴ = O(log P/P),
using Σ_(p>P)p⁻⁴ ~ 1/(3P³ log P). On this coupling, the truncated X is W_P(T) exactly. The clock differs uniformly from V_trunc by O_P(sqrt(log P/P)), and stays in a bounded time interval with probability tending to one. Brownian's uniform modulus on bounded intervals is O(sqrt(δ log(1/δ))) almost surely as δ→0. Together, these give the asserted probability bound for the truncated process against W_P(V_trunc).

Add the omitted signs independently. Their entire variance is
    P log P Σ_(p>P²)p⁻² = O(P⁻¹).
The L² maximal inequality controls the supremum of partial sums from this tail by O_P(P^−1/2), first on finite intervals of prime labels and then by completion. Also sup |V_P−V_trunc|=O(P⁻¹), so the Brownian correction for this omitted time is O_P(sqrt(log P/P)). Both are smaller than the bound displayed above. This proves the claim and makes the endpoint at t=0 legitimate despite the absence of a largest prime.

For smooth deterministic reads, integration against this clock recovers the white-noise covariance from the Legendre theorem. The process formulation is not a claim that the nonlinear MRB twist itself is Brownian as a function of the cutoff. Its two leading centered directions are particular reads of this clock, and have the correlation already identified in the [actual twist analysis](https://github.com/eliottcassidy2000/math/blob/c2dca8c866ff1f14ba67f216ea28e059bd51daee/research/mrb-prime-phase-real-intervals-two-scale-gaussian.md).
