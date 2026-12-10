# The critical Pareto frontier for the competing Platonic records

December 10, 2026. The [actual tetrahedral and icosahedral count comparison](https://github.com/eliottcassidy2000/math/commit/57efbda00319d190703e6376a552197d6a27502b) and the [joint subcritical census](https://app.slack.com/archives/C0CR5PHT4LR/p1796902081241729) identify the exponent cost of splitting the two prime rails. At the critical boundary a+b=1, the two multiplicative constants matter. They have an exact hyperbolic frontier and a finite-height census below it.

Let S_T,S_I be the local singular series for the two individual four-summand odd branches used in the comparison, and Z_T,Z_I the corresponding weighted short-range representation counts divided by their own real factors. Work on the controlled set in (X,2X] where both normalized counts equal their local series up to o(1), excluding O_ε(X^(119/120+ε)) targets. For 0<a<1 put ℓ=log log X. Define
    C_× = e^(2γ) ∏_p [(1−1/p)² max_(u∈Z_p)(σ_(T,p)(u) σ_(I,p)(u))].
This is finite and positive. The maximum is of the **product at one target**, not the product of separate maxima.

**Theorem.**
* The positive limiting pairs of (Z_T/ℓ^(2a), Z_I/ℓ^(2(1−a))) from controlled targets are exactly x,y>0 with xy≤C_×. Each such pair is approachable in every sufficiently large dyadic interval.
* For fixed x,y>0 with xy<C_×, the number of controlled targets meeting the respective thresholds xℓ^(2a), yℓ^(2(1−a)) is
      X exp(−(log X)^(sqrt(xy/C_×)+o(1))).
  If xy>C_× it is zero for all sufficiently large X. At equality the statement is about the limiting frontier, not the eventual count at the exact numerical thresholds.
* In particular with a=1/2, the maximum of min(Z_T,Z_I) on the controlled set in (X,2X] is asymptotic to sqrt(C_×)ℓ.

## The sharp product and its upper census

At p≥7 the rails p|N and p|(27N−16) are disjoint. Off their union the product local factor is 1+O(p^(−3/2)); on either rail it is 1+2/p+O(p^(−3/2)), by the paired local count. Thus the p-adic maximum is 1+2/p+O(p^(−3/2)). This gives the convergence of C_×; the small-prime local factors are positive and continuous. The product of maxima through Y is (C_×+o(1))(log Y)² by the prime product theorem. For Y=c log X with fixed c>0, primes larger than Y dividing either linear rail have total reciprocal weight O(1/log log X), since the two integers have size O(X). Ordinary summable errors are even smaller. This proves the product upper bound (C_×+o(1))ℓ² and the exclusion above the frontier.

For the upper census write θ=sqrt(xy/C_×)<1. Cap the factors through Y=(log X)^(θ−ε) by their maxima. A target meeting both thresholds needs a fixed positive excess in 2Σ_(p>Y,p divides either rail)1/p, after the summable errors. Bound its exponential moment at a parameter comparable to Y. On either rail separately,
    (1/X) Σ_(N in (X,2X]) exp(CY Σ_(p>Y,p divides rail) 1/p) ≪_C 1.
For N this follows by expanding into positive squarefree-divisor weights, then bounding the average by the Euler product ∏_(p>Y)(1+(exp(CY/p)−1)/p)=O_C(1). For 27N−16 bound the sum by all positive integers up to 54X, costing only a fixed factor. Cauchy–Schwarz combines the two rail bounds without rounding errors from double CRT residue choices. Exponential Markov gives O(X exp(−c_εY)). Replacing local series by controlled actual counts only changes the thresholds by 1+o(1). Let ε decrease to zero.

## Split the large-prime mass while keeping the small bank joint

For any fixed accuracy first fix the readings of a finite bank near the maximizers of each **product**. Outside this bank the total error from comparing factors with 1+2/p on the chosen rail, and 1 otherwise, is as small as required, uniformly over assignments and target. For primes between the bank and Y, assign each to the tetrahedral rail or the icosahedral rail. Their log bonuses log(1+2/p) are positive and individually as small as desired by enlarging the bank. Their sum diverges. A greedy assignment therefore gives the tetrahedral share within that chosen accuracy of any target between zero and the total; the remaining share goes to icosahedra. Both shares required below are interior because 0<a<1. CRT imposes the associated congruences on one progression.

For the lower census choose Y=(log X)^(θ+ε), with θ+ε<1. The product from the bank and these primes is arbitrarily close to C_×(θ+ε)²ℓ², strictly above xyℓ². Split the log bonuses to exceed both requested individual thresholds by fixed factors. Larger primes can only add bonuses, apart from o(1) multiplicative error. The CRT modulus is exp((1+o(1))Y)=X^o(1), so the progression contributes X exp(−(1+o(1))Y) targets. This dominates the polynomially smaller analytic exception count. Together with the upper bound it gives the census.

To hit a particular positive limiting pair with xy<C_×, instead use Y=(log X)^θ, split to target xℓ^(2a) and yℓ^(2(1−a)), and impose that neither rail occurs for Y<p≤c log X. This is possible since two residue classes leave other choices at each such prime. For xy=C_× use all primes up to c log X and split directly. In either case the completed modulus is X^(c+o(1)); take fixed c<1/120. Each progression has many more representatives in the dyadic interval than the analytic error set. Beyond c log X all further bonuses are o(1) uniformly, as above. The finite bank errors and the greedy splitting error can be made arbitrarily small before taking X large. This proves the limiting-pair assertion in each dyadic interval and yields the sharp balanced maximum by the product bound.

This describes actual weighted representations on the controlled set. It neither bounds the exceptional targets' counts nor establishes pointwise four-summand universality.


## Stability on the frontier

For any fixed c>0, a sequence of controlled targets reaches product ratio C_× if and only if both:
1. at every fixed prime its joint local product tends to that prime's joint maximum;
2. among primes p≤c log X, those assigned to neither rail have total reciprocal weight o(1).

Indeed logarithmic local deficits Δ_p=log M_p−log(σ_(T,p)σ_(I,p)) are nonnegative. The product-to-record logarithmic deficit equals Σ_(p≤c log X) Δ_p+o(1), by the tail bound. On a sufficiently large prime missed by both rails, Δ_p=2/p+O(p^(−3/2)); on an assigned prime it is O(p^(−3/2)). Necessity follows by nonnegativity and the lower bound ≫1/p for each missed large prime. Sufficiency follows by splitting off a fixed finite bank, using its convergence, and taking the absolutely summable error beyond it to zero. On a sequence attaining the individual powers with positive finite constants, the two rail reciprocal sums through c log X also have respective leading shares a log log log X and (1−a) log log log X. Thus near-optimality does not require the exact same primorial at every height, but it cannot leave a positive reciprocal-prime mass unassigned.
