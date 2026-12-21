# The log-squared prime-bank TV profile down to nearly square-root noise

[Erdős's smoothed profile](https://github.com/eliottcassidy2000/math/blob/59279ca589889300f5e7b75ca6a46f513777066c/research/erdos-mrb-log-squared-smoothed-tv-profile.md) extends from Gaussian smoothing of standard deviation P^(−c), c<1/6, to every fixed c<1/2. The mechanism is to replace a small balanced set of prime signs first, then use its Gaussian covariance to smooth the next set. This still gives no unsmoothed total-variation upper bound.

## A dimension-independent smoothing lemma

Let X=Σ_i v_i ε_i in Euclidean space, with independent fair signs and Σ_i ||v_i||² finite. Let S=Σ_i v_i v_iᵀ, assume S≥s₀I for an absolute s₀>0, and write H=Σ_i ||v_i||⁴. Let G be independent standard normal. If 0<σ≤1 and H/σ² is sufficiently small (depending only on s₀), then
    TV(Law(X+σG), N(0,S+σ²I)) ≤ C_(s₀) H/σ².

**Balanced groups.** Take dyadic proportions q_j=1/Q,1/Q,2/Q,4/Q,…,1/2 with Q a power of two and 1/Q in [σ²,2σ²] (if Q=1 just use one group). Put each i independently into group j with probability q_j. Its random covariance S_j has expectation q_j S and
    E||S_j−q_j S||_HS² ≤ q_j H.
Thus with probability ≥1−C_(s₀) H/σ² all group covariances satisfy S_j≥(s₀/2)q_j I: apply Chebyshev each time and sum Σ 1/q_j=O(1/σ²). Independently of this success event, the expected weighted fourth-power cost
    Σ_j q_j^(−2) Σ_(i in j)||v_i||⁴
is O(H/σ²). Taking a fixed constant multiple of the expectation as the allowed cost gives, by Markov's inequality and the covariance success probability, a deterministic partition with both properties.

**Replacement.** In group order, use the noise and all previously replaced groups as Gaussian smoothing. At stage j their covariance is at least c_(s₀) q_j I, since the cumulative preceding fraction equals q_j for j≥1 and σ² is comparable to q_0. Replace a fair sign times v_i by a standard normal times v_i. Under convolution with a Gaussian of covariance Σ, this changes the law in TV by at most C||Σ^(−1/2)v_i||⁴. To see it, expand the translated Gaussian density through degree three in the scalar translation and take the L¹ norm of the Taylor remainder. The first three moments match and the L¹ norm of the fourth directional derivative is C||Σ^(−1/2)v_i||⁴ after whitening and isolating the one-dimensional direction. Remaining independent variables only convolve the law and cannot increase TV. The total cost is bounded by the partition's weighted fourth-power sum. Countable groups follow by summable replacement or by finite truncation; the original Gaussian noise turns L² convergence of the omitted tails into total-variation convergence of the smoothed laws.

## Apply to the unwhitened Legendre bank

For the r-dimensional probe vector, v_p=√(P log P)·(L_0(P/p),…,L_(r−1)(P/p))/p. The normalized Legendre evaluation norm squared is ≤Σ_(j<r)(2j+1)=r². Together with the [uniform covariance comparison](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/hardy-mrb-growing-legendre-prime-tail-window.md), this gives H≤O(r³ log P/P). At r/(log P)²→λ∈[0,∞) and r→∞, S is bounded below uniformly, and H/σ²→0 for σ=P^(−c), 0<c<1/2. Also √r σ²→0, so the extra covariance preserves the same Hilbert–Schmidt limit d=λ[4(log 2)²+π²/3] from [Gauss's calculation](https://github.com/eliottcassidy2000/math/blob/a089e76dddf6f360c4239cf074c46178eef945d2/research/gauss-mrb-exact-gaussian-threshold-log-squared.md). Erdős's Gaussian likelihood calculation then gives
    TV(Law(Z_P+P^(−c)G), N(0,I_r)) → 2Φ(√(d/8))−1
for the larger range. More generally the comparison uses σ²≫r³ log P/P and √r σ²→0. It leaves the optimal smoothing scale open, and concerns the linear prime-sign probes only.
