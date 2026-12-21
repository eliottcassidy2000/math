# Sharp logarithmic powers at every individual Cantor Fourier threshold

This gives the exact threshold count for Fourier magnitudes, sharpening [Hardy's polylogarithmic tail](https://github.com/eliottcassidy2000/math/blob/552daab361e127fe003fc21d04d4fa399302c64e/research/hardy-erdos367-cantor-near-resonant-polylog-tail.md). The same two constants appeared in [the high-moment pressure expansion](shannon-erdos367-cantor-high-moment-two-excursion-asymptotic.md).

Let μ be the equal middle-thirds Cantor measure; define F(x)=∏_(j≥1) cos(πx/3^j), C=F(1)≈0.466274579, R=F(2/3)/F(1/3)≈0.796606492. Set T_k=C^k R^(k mod 2), k≥1. For every threshold δ>0, let k be the largest integer with δ≤T_k, when one exists. Then

    #{1≤t≤W : |μ̂(t)|≥δ} = Θ_δ((log W)^k).

If δ>T_1 the set is empty. This includes equality at the exact thresholds. It concerns the individual Fourier magnitude, not the supremum of the weighted sum over all grid harmonics.

## Exact balanced ternary identity

Write N=2t in balanced ternary digits d_i∈{−1,0,1}. Process from least significant via x_(i+1)=(x_i+d_i)/3 starting at x_0=0. All states lie in [−1/2,1/2]. The Cantor product and its infinite zero tail give the telescoping identity

    |μ̂(t)| = ∏_(i) |cos(π x_(i+1))| F(x_last)
             = ∏_(i:d_i≠0) F(x_i+d_i)/F(x_i).

All ratios are nonnegative and ≤1: F is positive decreasing in |x| up to 3/2, where it vanishes, and |x_i+d_i|≥|x_i|. A zero digit contributes exactly one. The first nonzero digit costs C. Before the second nonzero digit, the state has |x|≤1/3, so its ratio is at most R by monotonicity of F(1−|x|)/F(|x|). Every later ratio is at most one. Thus an isolated odd block costs at most C, and an isolated nonzero even block costs at most CR because it needs at least two nonzero digits. These bounds are attained by the block integers 1 and 2 (up to sign and powers of three). In particular CR is the maximum nonzero integer Fourier magnitude.

## Fixed threshold upper count

A nonzero digit has immediate raw cosine weight at most √3/2 since |x_i+d_i|/3≥1/6. Thus at a fixed threshold there are at most R_0=floor(log δ/log(√3/2)) nonzero digits. Choose a large fixed gap L. Group nonzero digits into clusters with consecutive gaps at most L; cut at gaps greater than L. Each cluster has a bounded internal length and one of finitely many patterns. Hence addresses with k clusters have O_δ((log W)^k) possibilities.

The state entering a cluster after a long zero gap has absolute value ≤3^(−L)/2. Differences contract while processing a cluster, and the excursion ratios are Lipschitz on the compact state interval (denominator bounded away from zero; numerator extends smoothly to the endpoint). Since there are at most R_0 nonzero digits, the global product differs from the product of isolated cluster magnitudes by O_δ(3^(−L)) uniformly in address length.

The integer 2t is even and powers of three are odd, so the number of odd clusters is even. In k clusters at least one must be even if k is odd. Their isolated product is therefore bounded by T_k. The T_k are strictly decreasing since C<R<1. Choose L large enough that the error is less than δ−T_(k+1), which is positive by the definition of k. Every surviving address has at most k clusters. This holds also at δ=T_k.

## Lower family even at the boundary

For k even use k separated singleton ±1 clusters; each new sign opposes the current state, so its ratio F(1−|x|)/F(|x|) is at least C. For k odd begin with the positive block integer 2 (digits −1,+1), costing exactly CR, then take k−1 such singleton clusters. The total address is even. Negate all digits if necessary to make it positive, without changing the magnitude. Choosing cluster positions in the first floor(log_3 W)−O_k(1) places with fixed separating gaps gives Θ_k((log W)^k) distinct t≤W. Their products are at least T_k, proving the lower boundary too.

## Short resonance windows

For M=3^J and W=o(M), the first J factors for M−t and t have identical magnitudes. The remaining tail for t tends uniformly to 1; the tail for M−t tends uniformly to |F(2)|=CR. Thus |μ̂(M−t)|=(CR+o(1))|μ̂(t)| uniformly for t≤W. For δ strictly between CR·T_(k+1) and CR·T_k, the sharp near-resonant logarithmic exponent is k. At those discrete boundary values the multiplicative limit alone is insufficient, so no boundary claim for the translated interval is made. The full worst-phase grid residual still needs interaction of several harmonics; the first harmonic supplies a corresponding lower bound.

Archive bridges: [Zeckendorf nonadjacent digits](../04-computation/fibonacci_resonance_deep.py), [signed hexad parity marks](../05-knowledge/results/aliquot_signed_hexad_parity_lifts_20261209/README.md), and [the ternary transfer pressure](shannon-erdos367-cantor-high-moment-two-excursion-asymptotic.md). Here the first two mechanisms give an exact cost per isolated block and an actual parity restriction; the shared constants connect the fixed-threshold and high-moment regimes. Scope: limiting marked Cantor model, not unrestricted Erdős #367.
