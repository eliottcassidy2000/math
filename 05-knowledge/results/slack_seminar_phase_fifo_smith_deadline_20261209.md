# FIFO attains both the phase deadline and the balanced Smith list

Join [Shannon's majorization via uncrossing](https://app.slack.com/archives/C0CR5PHT4LR/p1796857733177839), the [capacitated greedy deadline](slack_seminar_phase_capacitated_parallel_depth_20261209.md), and the [balance rule for selectable placements](slack_seminar_phase_optimal_token_placement_20261209.md). In this monomial transport model, a token's total forward movement is its exponent in uniformizer steps.

Fix the starting profile A, the full edge quotas g, and hence the terminal profile \(B_i=A_i+g_{i-1}-g_i\). A token can travel at most one phase per round and each edge may have its own positive per-round capacity. Indices of phases have period q.

**No tradeoff.** Run the edge-count-maximizing greedy schedule, and when there are more tokens at a phase than can move, move the ones furthest forward in the fixed lifted order first (FIFO for the physical queue). This schedule reaches the exact minimum deadline and its terminal exponent list is the order-preserving one, hence majorized by every feasible matching's exponent list. Thus it simultaneously minimizes every convex exponent cost and the round count. In particular a specified maximum exponent H can be met by the fastest schedule whenever it can be met at all.

## Lifted queues and the exact exponent distribution

Unroll the cycle periodically to the integer line, with all labels extended by the same period in token rank. Let \(I_a\) be the final index of a token initially at or before cut a. At time T let \(X_a(T)\) be total crossings of edge \(a\to a+1\) in the cyclic schedule. Each actual crossing on that edge gives exactly one crossing at a given lifted copy of it over the periodic label set. For any order-preserving schedule,
\[
 J_a(T)=I_a-X_a(T)
\]
is therefore the final index still at or before that cut. FIFO preserves lifted order: tokens already a step apart cannot strictly overtake in one round, and at the same phase a suffix of the ordered labels moves. Greedy counts are unaffected by which labels move. Consequently its terminal ranks are defined by \(J_a=I_a-g_a\). This also shows its lifted labeled positions dominate those of any other order-preserving schedule at each round, since greedy maximizes \(X_a(T)\) for every a.

Let \(N_{>H}\) count the terminal balanced exponents larger than integer \(H\ge0\), over one period of initial labels. A label whose start is a has index in \((I_{a-1},I_a]\). It has exponent >H exactly when it finishes beyond cut \(a+H\), i.e. its index is greater than \(J_{a+H}\). Thus
\[
 N_{>H}=\sum_{a\bmod q}
   \min\left(A_a,\ \left[g_{a+H}-\sum_{t=1}^H A_{a+t}\right]_+\right).
\]
This gives the entire balanced Smith list by differencing the tails, without tracking each token. In particular for H=0, the positive-exponent count is \(\sum_a\min(A_a,g_a)\).

A sharper cap test also follows by using all prefix labels, not just those initially at a. All individual travel lengths are ≤H iff \(J_{a+H}\ge I_a\) at every cut a: every label initially at or before a must have reached a phase at or before \(a+H\), and conversely apply this to the individual starting phase. Equivalently
\[
 g_{a+H}\le \sum_{t=1}^H A_{a+t}\quad\hbox{for all }a.
\]
By the unlimited-bandwidth interval formula, this is precisely completion by H rounds with unlimited edge bandwidth. Hence **the smallest possible maximum exponent equals the unlimited-bandwidth deadline**, even when bandwidth in the actual comparison makes the fastest realizable schedule take longer. The complete finite-capacity deadline and the exponent cap can both be computed before choosing any labeled transport.

The convex-cost claim uses the order-preserving majorization lemma: swapping reversed endpoints on the cover preserves the sum, produces two legal intermediate-length displacements, and is a two-coordinate averaging step; the integer periodic inversion potential yields the sorted matching. This comparison allows arbitrary matching of tokens with the same endpoint profile; an independently fixed labeled endpoint identification would impose an extra constraint.
