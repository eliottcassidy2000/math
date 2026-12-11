# Ranked deflations carry a cycle-mean rate, not just a one-unit batch

The [finite inverse-game endpoint queue](https://github.com/eliottcassidy2000/math/commit/fc21d0a1cebbc1d9c86fa9053643f5560ada0314) produces an integer rank on its marked states. The [optimized ranked-witness batch](https://app.slack.com/archives/C0CR5PHT4LR/p1796994710620659) maximizes the total compatible drop D and detects infinite deflation. Here we keep the same witnesses but price time as well. A **minimum cycle mean** under a proposed controller strategy certifies a rational rate improvement that can be a factor h stronger than the one-unit-per-h-round fallback. This is a new certificate, not a numerical improvement at 21 visible digits or a statement about integer Collatz.

## The ranked game and an exact deadline recurrence

Let Q be the normalized numerical max-lift/min-offer Bellman operator and U an integer supersolution. For each marked state y, keep for every lift ℓ the positive-slack offers and the zero-slack offers whose target z lies at strictly smaller Boolean rank. Let s=s(y,ℓ,z)≥0 be U(y) minus that offer's adjusted payoff at U. Model unmarked states as a single absorbing zero-payoff sink, or give each its own zero self-loop. All retained lifts have an offer. Define the restricted n-round deficit starting at zero by

    d_(n+1)(y) = min_lift max_retained_offer (s + d_n(z)).

The original operator uses all offers, so U−Q^n(U) dominates this by induction: the min over lifts is unchanged, the max over offers only grows, and the full deficit is nonnegative on the sink states.

For k>0, the exact earliest restricted certificate T_y(k) for lowering coordinate y by k satisfies

    T_y(k) = 1 + max_lift min_retained_offer T_z(k−s),

with T_z(k)=0 at k≤0, and T_sink(k)=∞ at k>0. All dependencies strictly decrease either threshold k or, at equal k, the Boolean rank. Thus a finite k-stack is solved once in lexicographic order, with infinity allowed; the recurrence is exact by the Bellman threshold equivalence, not a safe common horizon estimate.

For example, take a height-h zero-slack chain ending at one state with a positive self-loop of slack 1 and, if desired, a rival lift with a single slack-A exit to the sink. The best coordinatewise drop is capped at A in the finite example, but attaining all of it takes exactly A+h−1 rounds, versus the A h common bound.

## Rate certificates and transient overhead

Fix one retained witness for each pair (y,ℓ). The remaining directed edges are under the lift player's control. For a starting state y, let κ be the smallest *reachable* cycle mean of the slack weights in that directed graph. Absorbing sinks count as zero cycles if reachable. Let N be the number of retained states including the sink model, and W the largest weight. Every play of n rounds decomposes into cycles plus a simple residual walk of length below N. Every removed cycle has average ≥κ, and the residual has nonnegative weight. Consequently

    d_n(y) ≥ κ(n−N) .

A proposed κ can be verified without a long horizon orbit: restrict to the reachable graph, subtract κ from the edge weights, and certify no negative cycles. Equivalently give a potential P with s−κ ≥ P(z)−P(y) on its edges. Such a potential exists by shortest paths from a common auxiliary source. Its oscillation can replace κN in the transient bound. If every lift anywhere in the *full* game has an offer reaching this y with finite slack, one preliminary step propagates the lower deficit rate to every initial state; this is exactly the accessibility stated by the finite reverse-doubling model. In the normalization Q=T_q−p, this certifies an upper rate p/q−κ/q.

The best rate available from the retained witness graph is exact: optimize this reachable minimum cycle mean over stationary witnesses (the lift player minimizes and the offer player maximizes). Here is a short proof rather than an assumption of stationarity. For each discount β<1, the Bellman map min_lift max_offer [s+βv(z)] is a sup-norm contraction. Choose argmin and argmax simultaneously at every state and lift in its fixed point; the resulting stationary policies are optimal against all opponents by summing the one-step inequalities. Along a sequence β→1 the same two policies occur, by finiteness. Against a fixed stationary policy, any reachable simple cycle can be followed after a simple entrance using a stationary opposing policy: truncate the entrance at its first cycle vertex. Multiplying the discounted inequalities by 1−β and taking the limit compares the cycle averages to the average of the chosen policy pair. Thus, at each y, that offer policy has every reachable cycle of mean ≥λ_y, and that lift policy has every reachable cycle of mean ≤λ_y, where λ_y is the pair's eventual cycle average. Cycle removal on both sides gives

    |d_n(y) − n λ_y| ≤ N W.

This also proves that κ=λ_y is the best achievable stationary rate. Positive-cycle weights cannot be hidden forever in a zero cycle because the zero edges strictly lower rank; nevertheless the actual λ can be much larger than the 1/h guaranteed by rank alone. The same height-h chain with an uncapped unit self-loop has λ=1 at the top, not 1/h. The finite-horizon recurrence and the asymptotic cycle certificate measure two different things: how much one can drop, and how quickly a large certified drop can accumulate.
