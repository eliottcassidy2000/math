# Consecutive signed-window shifts: an exact finite renewal law

[The joint sparse poset law](hadamard_signed_window_joint_sparse_poset_cubic_law_20261211.md) found that adjacent shifts share very little quadratic activity. For an arbitrary fixed consecutive bank of s shifts, the same geometry gives an exact all-orders formula, and the extensive interaction is delayed to order **p^(s+1)**.

For a Bernoulli(p) board 0,...,F pinned 1 at 0 and 0 at F, impose x_i≤x_(i+d) for every valid i and every d=N,...,N+s−1, where N>F/2 and q=F−N≥s. Put M=q−s and a=p/(1−p). The simultaneous success probability is exactly

    p^s (1−p)^q Z_M,

where the complete finite-board generating function is

    Σ_(M≥0) Z_M z^M
      = 1 / [(1−z)(1−G_s(z))],
    G_s(z) = a [Σ_(d=1)^(s−1) p^d z^d + p^s z^s/(1−z)].

## Why only distances between selected tails matter

Because N>F/2, all constraints join a tail to a sink and no index plays both roles. The 1 pin forces the s sinks N,...,N+s−1 to 1. The 0 pin forces the tails q−s+1,...,q to 0. The M remaining tails are 1,...,M. Each selected tail x requires all sinks in [N+x,N+x+s−1]. The selected positions x_1<...<x_k, with x_0=0 the pinned tail, force exactly Σ_i min(s,x_i−x_(i−1)) additional sinks, since the rightmost already processed interval has its right endpoint at N+x_(i−1)+s−1. Occupied tails change the factored all-zero tail probability by a^k. After factoring the pinned sinks, pinned-zero tails and all free tails set to zero, the weight of each positive gap d is therefore a p^min(s,d). A nonnegative unused suffix completes the derivation.

For example, s=2 and M≥1 the coefficient of p² in log Z_M is 1, while the coefficient of p³ is M, agreeing with the adjacent-pair correction. But s=3 pushes the bulk term to quartic, leaving a boundary p² term: the cost of the shortest first gap does not imply a positive *density* of such short gaps.

## Uniform bulk scale

Let ρ_s(p) near 1 be the real zero of
    H(z) = 1−z − a[(1−z)Σ_(d=1)^(s−1) p^d z^d + p^s z^s].
At fixed s and small p there is exactly one root inside |z|≤2, simple, by the comparison with 1−z on the circle. It satisfies ρ_s=1−p^(s+1)(1+O_s(p)). Removing the simple pole gives
    Z_M = A_s ρ_s^(−M) + O_s(p² 2^(−M)),
    A_s = −1/[ρ_s H'(ρ_s)] = 1+O_s(p²).
Indeed the pole-subtracted function is uniformly O_s(p²) on |z|=2, where both the full function and the pole approximation differ by O_s(p²) from (1−z)^(-1). Thus, with no upper bound on M,
    log Z_M = M log(1/ρ_s) + O_s(p²),
    log(1/ρ_s) = p^(s+1)(1+O_s(p)).
Keeping the root exact, rather than replacing it by its first expansion, avoids multiplying an uncontrolled residue by arbitrarily large F. In the limit M p^(s+1)→λ finite the ratio to the bare pinned law tends to exp(λ), including λ=0. This is a consecutive joint-event law, not a statement that arbitrary separated shifts have the same entropy.

An exhaustive direct Bernoulli enumeration at p=0.3 matched the formula for (F,N,s)=(9,5,2),(10,6,3),(12,7,4),(13,7,4),(8,5,1),(7,4,3).
