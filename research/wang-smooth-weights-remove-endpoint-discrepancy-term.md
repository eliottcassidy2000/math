# Smooth tapers suppress the real-power endpoint discrepancy

Take α>0, 0<θ<43/117 and a fixed nonnegative nonzero w in C_c^∞((1,2)). Give αn^θ modulo 1 probability proportional to w(n/N), and denote interval discrepancy of its k-fold convolution by D_(k,w). Then
```
D_(2,w) ≪ (log N)/N,
D_(k,w) ≪ N^(−ρ),  k≥3,     ρ=(2(k−1)−(k−2)θ)/k.
```
In particular the sharp cutoff's leading N^(−kθ) endpoint contribution for k=2,3 disappears. This is weighted sampling of ordinary integers, not a theorem for primes.

**Second moment survives the taper.** [Wang, Theorem 1.1](https://arxiv.org/html/2612.20263v1#S1.SS1), by dyadic decomposition of an initial segment and Minkowski in h, gives
```
||Σ_(n≤X)e(αhn^θ)||_(2,h~H) ≪ sqrt(HX)+X^(1−θ)/sqrt(H)
```
uniformly for X≤2N. For summations with integer block ends, floor roundings add at most O(sqrt(H)log(2X)), absorbed in sqrt(HX). Both geometric series converge since θ<1. Summation by parts against w(n/N) has bounded total variation, so the tapered exponential sum S_w has the same bound with X replaced by N. Its normalization W_N=Σ w(n/N) is asymptotic to N∫w.

**Suppress the low end.** Apply Poisson summation to t↦w(t)e(α h N^θ t^θ) on the scaled t=n/N axis. For h≤c N^(1−θ) with c fixed sufficiently small the nonzero dual integers have phase derivative bounded below by a constant times N times their absolute index on the support. All higher derivatives there are O(hN^θ)≤O(N). Integrating by parts repeatedly, with no boundary terms, gives nonzero-dual contribution O_A(N^(−A)) to S_w/N after summing the dual integers. The zero-dual integral is O_A((hN^θ)^(−A)) by the same argument. This erases all fixed-frequency endpoint phases from the sharp-block profile.

**Optimize the upper end.** For H≥cN^(1−θ) Wang gives Σ_(h~H)|S_w/W_N|²/h≪N^(−1). The standard second-derivative estimate on partial intervals, followed by summation by parts with the taper, gives a pointwise bound
```
sup_(h~H)|S_w/W_N| ≪ H^(1/2)N^(θ/2−1) + H^(−1/2)N^(−θ/2)
                       ≪ H^(1/2)N^(θ/2−1)+N^(−1/2).
```
Use the Erdős–Turán inequality with cutoff M=N for k=2 and M=floor(N^ρ) for k≥3. The low end is negligible. For k=2 the high end costs O(log N/N). For k≥3 apply the second moment and the (k−2)-th power of the pointwise bound: the positive power of H sums geometrically and costs N^(−(k−1)+(k−2)θ/2) M^((k−2)/2). This equals O(1/M) at the claimed ρ. The other term is O(log N·N^(−k/2)), strictly smaller for k≥3. The theorem does not assert that this smoothed rate is sharp.

The useful transfer is to split the jobs: the physical-space taper removes coherent endpoint bias, while the frequency-window estimate pays for the remaining energy. A mere vanishing of a global signed sum would not by itself imply either ingredient.
