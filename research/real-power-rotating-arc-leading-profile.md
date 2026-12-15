# The leading rotating-arc profile for a real-power block

This extends the [variance bound](real-power-random-arc-second-moment.md) with the actual moving leading term. Use [Wang's Theorem 1.1](https://arxiv.org/html/2612.20263v1#S1.SS1) for fixed α>0 and 0<θ<43/117. Let μ_N be the normalized measure of αn^θ mod 1 for N<n≤2N, and Z_l(u)=μ_N([u,u+l))−l on the circle. Put a=α N^θ mod 1, b=α(2N)^θ mod 1. For 0≤l≤1, define the continuous periodic function K_l by Fourier coefficients (convention e(hx)=exp(2πihx))

    K̂_l(h)=−(e(hl)−1)/(2πih)^2   for h≠0,     K̂_l(0)=0.

Then with L² norm over the uniformly rotating location u,

    N^θ Z_l(u) = [2^(1−θ) K_l(u−b) − K_l(u−a)]/(αθ) + o_L²(1),

uniformly in l. In particular the leading variance is the squared L² norm of this explicit endpoint profile times N^(−2θ), with an additive o(N^(−2θ)) error. The phases can move with N; no convergence of the phases is assumed.

**Proof.** Use the Fourier convention μ̂(h)=∫e(−hx)dμ(x). At a fixed nonzero integer h, replacing the exponential sum by its integral costs O_h(1+N^θ), by the total variation estimate on the summand along [N,2N]. Integration by parts on the integral gives the main endpoint term with remainder O_h(N^(1−2θ)); a second integration by parts gives this bound using derivative φ′(t)=−αhθt^(θ−1). Because θ<1/2,

    N^θ μ̂_N(h) = −[2^(1−θ)e(−hb)−e(−ha)]/(2πihαθ)+o_h(1).

For Z_l(u)=∫1_[0,l)(x−u)dμ_N(x)−l, its h-th coefficient is μ̂_N(h)(e(hl)−1)/(2πih), since the reflected interval indicator has that coefficient. Multiplying the two frequency factors gives the stated endpoint combination. The infinite Fourier series converges absolutely.

For H dyadic, Wang gives Σ_{h~H}|μ̂_N(h)|² ≪ H/N+N^(−2θ)/H. The squared L² tail of N^θ Z_l after frequency M is therefore O(N^(2θ−1)/M+M^(−3)), using the uniform interval bound 1/(π|h|). The model tail is O(M^(−3)) as well. First let N grow at fixed M and then let M grow. This proves uniformity over l and the variance statement. It does not assert a pointwise or worst-arc asymptotic or extend the exponential sum estimate to primes.
