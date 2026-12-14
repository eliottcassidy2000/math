# Growing exact slope moments can leave Hall instability unchanged

The [spaced fixed-moment construction](https://github.com/eliottcassidy2000/math/blob/49e66bba2cd224bde05e3f26f70c570c338ade69/research/erdos600_hall_balanced_near_collisions_keep_the_rate_20261214.md) can be made to work with order sqrt(log H) prescribed moments, without changing the sharp amplification powers. The transfer uses sign alignment, rather than disjoint copies.

Let moments j=0,...,K agree (including both shore totals), and put T=K(K+1)/2. For each fixed ε>0 and T≤(1−ε)log_2 H, there are moment-matched tree profiles on both shores ≤H attaining Theta_(m,ε)((log H)^m) amplification for the binary binomial partner (1+z)^m, and Theta_ε((log H)^2) for the two-rail Laplacian. In the single binary rail, if 2^T>2H then the moments already distinguish all profiles on shores ≤H, with or without a noisy tensor read. Thus the leading threshold for moment-only identification on a single rail is K~sqrt(2 log_2 H).

## Alignment permits overlap at no cost in norm

Use the [binomial witness](https://github.com/eliottcassidy2000/math/blob/7b8a6278473e141faea8a0e8944f2537d00c4eb4/research/erdos600_hall_tensor_binomial_sharp_finite_condition_20261214.md) or the [Laplacian witness](https://github.com/eliottcassidy2000/math/blob/36efdabf068f3648dad47913464caf9299b13236/research/erdos600_hall_nonseparable_laplacian_log_squared_condition_20261214.md), choosing a nonnegative bump before checkerboard modulation in the latter. Their coefficients have one checkerboard sign: all coefficients at i (or at (i,l)) have sign (−1)^i (respectively (−1)^(i+l)), allowing zeros. Multiply the discrepancy U by
```
B_K(z)=product_(j=0)^K (2^j−z).
```
This zeros the specified moments exactly. Every term contributing to a given output coefficient has the same sign, so ||B_K U||_1=||B_K||_1||U||_1 despite overlap, and the corresponding slope-weighted absolute mass also multiplies exactly. Convolution with any partner commutes, and Young's inequality shows its output grows by at most ||B_K||_1. The amplification cannot decrease. Multiplication leaves integer coefficients and uses only nonnegative prime exponents for these witnesses.

Both shore budgets grow by at most a fixed constant times 2^T, since
```
||B_K||_1=2^T product_(j=0)^K (1+2^(−j)),
sum_i 2^i |[z^i] B_K|=2^T product_(j=0)^K (1+2^(1−j)).
```
The products are bounded uniformly in K. Choose the original width a sufficiently small ε-dependent multiple of log H; each original budget can then be ≤H^ε divided by a fixed constant. The enlarged budgets fit H. The tree realization theorem applies to each signed half. The upper bounds continue to hold since requiring the moments only restricts inputs.

## Binary moment-only threshold

On a single binary rail r_0·2^i, the moment equations for a signed discrepancy are exactly U(2^j)=0, since r_0^j is a fixed nonzero multiplier. Translate the least occupied exponent to zero; this leaves an integer polynomial V with nonzero constant term and the same positive roots. By monic integral division, V is divisible in Z[z] by product_(j=0)^K (z−2^j). Hence |V(0)|≥2^T, but each source coefficient discrepancy is at most H (and the full mass at most 2H). In particular the stated obstruction follows; the stronger sufficient test is 2^T>H. Conversely B_K alone, split by coefficient signs, gives a nonzero equal-moment pair of trees with individual budgets O(2^T). The true threshold in log_2 shore budget is therefore T+O(1), without assumptions about amplification in that bounded-width transition window.

This moment-only obstruction is for a single binary rail. It does not claim that mixed cosets or genuinely multirail moment tomography have the same identification threshold, nor does it settle Erdős #600.
