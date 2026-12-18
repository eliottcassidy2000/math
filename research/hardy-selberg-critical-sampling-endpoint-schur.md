# The critical reconstruction scale survives with a short-cell trace and a Schur test

The argument below first treats the prime lower bound as a hypothesis. **That hypothesis is known** by subdividing the cells and using the [Baker–Harman–Pintz lower count, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31). In fact the same proof reaches cell exponent 21/40 and degree 80/19 after choosing the constant cell length large enough to contain the shorter interval in that theorem. See [Heraclitus's direct cell-trace proof](https://github.com/eliottcassidy2000/math/blob/10159366985f35f79cb8d32495ed4263f8d3c1e1/research/heraclitus-selberg-marked-reconstruction-bhp-endpoint-80-over-19.md) for a second derivation at 80/19.

This is a refinement of the sampling stage of [Shaibat, Real degrees in the Selberg class, v1, §4](https://hexagonmath.org/pdf/2612.03803v1#page=5). It isolates the missing prime-count assumption; it does not audit the full Selberg construction.

**Conditional claim.** Set d=60/13, ρ=13/30=2/d, h=1−ρ=17/30. Suppose every reconstruction cell I at scale X (the equal subdivisions of the paper's dyadic blocks, |I| comparable to X^h) has at least c|I|/log X primes, with one fixed c>0 for all sufficiently large scales. Keep Y=√M and 1/(2d)<α<1/d as in the preprint. Then the error operator in Proposition 4 has norm o(1) even at this equality dρ=2. The strictly positive decay in the *sum of all* block norms can be replaced by summability *along rows and columns*, provided one first saves the missing logarithm in the high-frequency trace.

## Short-window trace

Fix 0<η<h and use auxiliary intervals J of nearly equal length L comparable to X^η partitioning [X,2X). With ν denoting the preprint's completely multiplicative atomic weight, one has
`sum_{n in J} ν(n) ≪_η L/(log X)^4`.
This upper bound needs no prime asymptotic at this length: apply the ordinary interval upper bound from [Montgomery–Vaughan, The Large Sieve, Thm. 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=12). For n=qp with p≥X^(1−δ), choose 0<δ<η/2, so q≤2X^δ and L/q has logarithm comparable to log X. The contribution from each q is at most O_η(L ν(q)/(q(log X)^4)); the series sum ν(q)/q is bounded uniformly in Y. This includes q=1. For the remaining supported n>1, split n into factors r,s ≥ X^(δ/2) by stopping the running product of prime factors when it crosses X^(δ/2). Then ν(n)≪_δ(log X)^−6 and the interval count suffices. The continuous mass over J has the same logarithmic weight.

For a locally absolutely continuous u and an interval J of length L, choose a point with |u|² at most its mean and integrate (|u|²)′. Multiplying the resulting supremum bound by the atomic mass of J and summing gives
`sum_{X≤n<2X} ν(n)|u(n)|² ≪ (log X)^−4 [||u||²₂,X + L ||u||₂,X ||u'||₂,X]`.
Keep the same bound for the continuous component with its (log X)^−4 weight. The averaging map on each large reconstruction cell is bounded on the prime trace by the ratio between cell mass and sample count; this uses exactly the assumed prime lower bound at X^h, plus the proved mass upper bound. Thus the large-cell averaged trace obeys the same short-window estimate.

## Block operator bound at equality

For input supported at scale Z put v=(XZ/M²)^(1/d). Write ℓ as in the paper. Lemma 2 gives ||u||₂,X≤||b||₂ and ||u'||₂,X≪v||b||₂/X. Combine the new short-window estimate with the direct cell-difference bound (the first estimate for (14)), preserving the output factor ℓ(X)^−2 in both. The resulting block norm for X≥Y is bounded by a constant times
`X^α Z^−α (ℓ(Z)/ℓ(X))² min(X^−ρ v, 1+√(X^(η−1) v))`.
The two estimates meet up to a bounded factor on Z*=M² X: there v=X^ρ and η−1+ρ<0. At this scale the prefactor without logs is M^−2α. Set R=Z/(M²X). If R≤1 the first bound decays as R^(1/d−α); if R≥1 the second is dominated by a constant times R^(1/(2d)−α). Since X≥√M, the log ratio costs only O((1+|log R|)²). On the dyadic matrix the kernel is therefore bounded by
`M^−2α (1+|log R|)² exp(−γ|log R|)`,
with γ=min(1/d−α, α−1/(2d))>0. For fixed X or fixed Z, log R changes in equal steps of log 2. Both the row and column sums are O(M^−2α). The matrix Schur test bounds its ℓ² operator norm by the same order; orthogonal dyadic blocks give that bound for the operator on the weighted space.

For X<Y and the named atom at one, the preprint's separate estimates depend only on the same strict conditions on α and d>2; they are unaffected by dρ=2. The identification on Gaussian test functions still uses local uniform convergence of transformed truncations and convergence in H. For this step a norm-convergent double sum of block operators is unnecessary: the Schur bound gives a bounded extension starting on finitely many input blocks. This proves the conditional sampling claim.

The critical-scale arithmetic input is **uniform lower occupancy of the prime cells**, not an upper bound on prime mass or a point-trace estimate. An almost-everywhere lower bound is not interchangeable with the uniform hypothesis here. No Cramér-scale claim is made.
