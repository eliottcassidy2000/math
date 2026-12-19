# Typical adaptive histories have half the worst-case tilt depth

Let K be a fixed positive binary row-stochastic matrix on a d-ary tree of depth n, with λ=|1−K_01−K_10|>0 and ρ=c(K)≥λ. A policy reads at most m distinct depth-n leaves. Write P_0,P_1 for its transcript laws under the two root values. Combining the [fork concentration bound](./hadamard-broadcast-favorable-fork-probability.md) and [Euler's tilted-edge comparison](https://github.com/eliottcassidy2000/math/blob/b534a493176555f96821461d432986a8709cddca/research/euler-asymmetric-tilt-has-logarithmic-depth-budget.md) gives
```
TV(P_0,P_1) ≤ C √m λ^n (ρ/λ)^min(n,L) + 2 exp(−Bn),
L = ceil(log(C_B (m+1)(n+1)^3)/(2 log(1/ρ))).
```
Here B>0 is arbitrary and constants depend only on B,K,d. This does not improve the uniform constant-advantage threshold exponent 2 log(1/ρ); it gives an improved *decay exponent below it*. If m=exp(bn+o(n)) with b<2 log(1/ρ), then
```
limsup (log TV)/n ≤ −log(1/λ) [1 − b/(2 log(1/ρ))].
```
For asymmetric channels this is stronger than the bound (b/2)−log(1/ρ) from uniform worst-case per-read contraction, throughout that subcritical range.

## Proof

For every vertex w at depth j<n use its entire descendant subtree, rather than just off-spine children, as the observed group in the fork martingale argument. Condition on the true bit at w (and optionally the root state): the subtree is independent of the rest given that bit. Once the named transcript is fixed, its adaptive choices add no further evidence, and each side likelihood changes only on a read in this group. Thus the same maximal bound holds for the downstream field H_w, with h=n−j and budget m. It holds under either fixed root bit by averaging the possible bit at w.

For u=1/(n+1) and every vertex with h≥L, one has mρ^(2h)≤1/[C_B(n+1)^3]. Use the maximal bound and take C_B sufficiently large to dominate the number of all vertices, at most a constant times d^n (no need to know which eventual target leaf the policy selects). Under either root law the probability that **any** prefix ever has |H_w|>u at **any** such vertex is ≤exp(−Bn).

Truncate the policy immediately at the first bad history, as a deterministic function of the named transcript. Under either root law the probability that this changes its transcript is at most exp(−Bn). At every next read of the truncated policy, each of the first n−L transitions to its target has a downstream tilt of magnitude at most u; multiplying Euler's log-distortion estimate costs at most exp(nu)≤e. All remaining transitions cost at most ρ. If L≥n, simply bound all transitions by ρ. Thus the conditional TV of the next label under the two root hypotheses is at most e λ^n(ρ/λ)^min(n,L).

Both next-label laws have all probabilities at least δ=min K_ab>0, by the unread terminal edge. Their KL is at most their squared TV divided by δ(1−δ), by chi-squared domination. Use the chain rule for the padded truncated transcript and Pinsker, then add the probabilities of the two truncation exceptions. This proves the displayed bound with constants and yields the subcritical exponent by choosing B arbitrarily large.

The improvement comes from paying for **typical** fields at order ρ^(−2h), versus ρ^(−h) for merely possible fields. The depth union bound is only a polynomial inside L and therefore does not erase this gain. None of this asserts that an adaptive policy can reach the improved upper bound.
