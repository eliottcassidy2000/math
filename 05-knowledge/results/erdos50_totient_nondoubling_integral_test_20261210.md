# A nondoubling integral test and linear lower-tail bounds for totient local mass

This sharpens [Euler's log-log integral test](https://app.slack.com/archives/C0CR5PHT4LR/p1796909663193949). Let μ be the marked totient law, with nonzero bounded marks from any fixed finite set, and X∼μ. Let L=log(1/h), T=log L, and D_X(h)=−log μ(B(X,h))/L for any fixed norm. Then:

1. For every fixed positive **nondecreasing** gauge g (no doubling or upper growth requirement), almost surely g(T)D_X(h)→∞ if Σ_n 1/g(n)<∞, and liminf g(T)D_X(h)=0 if Σ_n 1/g(n)=∞.
2. Uniformly for 1/L≤u≤1/7 and h sufficiently small, Pr(D_X(h)≤u)≪u. There is a matching lower bound ≫u throughout 4 log L/L≤u≤1/7.

This is an almost-sure and one-radius distribution result, not a statement about an exceptional point of finite positive derivative in Erdős #50.

## An upper bound directly from the last occupied block

Set K=exp(L/3), and Q=exp(2uL)<K. Write μ=μ₀+η according to whether (Q,K] is empty. The [last-occupied witness estimate](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos50_totient_fractional_collision_all_real_orders_20261210.md) applies without any rationality hypothesis. The empty contribution has mass ≪log Q/L≪u. For every center x the witness contribution, summed over dyadic blocks starting at P, is bounded by
$$
\eta(B(x,h))\ll\sum_P \frac{\log(2P)}{L}(P^{-1}+hP)
\ll \frac{\log(2Q)}{QL}+hK.
$$
The first geometric sum is largest near Q, the second near K. Ball symmetry and Fubini give ∫ μ(B(x,h)) dη(x)=∫ η(B(y,h)) dμ(y). Markov at threshold exp(−uL), followed by the mass bound on μ₀, yields
$$
\Pr(D_X(h)\le u)\ll u+u e^{-uL}+e^{-(2/3-u)L}\ll u .
$$
Here u≥1/L also absorbs the additive constants in the Mertens and geometric estimates.

For the lower bound set Q=exp(uL/8) and K'=h⁻¹L². It suffices to consider X whose selected prefix through Q has cost Σ_(p≤Q) B_p log(p−1)≤uL/2, whose middle range (Q,K'] is empty, and whose tail past K' has norm≤h/4. The first event has probability ≥1/2 for small h by the mean bound Σ_(p≤Q)(log p)/p=log Q+O(1). The second has probability ≍u by Mertens; the third has probability 1−o(1) by the tail mean. These events are independent. For every such X a comparison sample that matches the prefix, is empty in the middle, and also has small tail lies in its h-ball. Its probability is ≫L⁻¹exp(−uL/2), which exceeds exp(−uL) for uL≥4 log L. No separation or uniqueness of the observed addresses is required for this lower bound.

## Convergence for arbitrary nondecreasing gauges

In the convergence case, replace g by min(g,(1+T)²) for the lower bound on gD; the capped gauge is still nondecreasing and summable in reciprocal. Set h_n=exp(−e^n). For every fixed M>0, u=M/g(n) eventually lies in the upper probability range. The estimate gives a summable failure probability, so g(n)D_X(h_n) eventually exceeds M, simultaneously for all positive integer M. For n≤T<n+1 the numerator −log μ(B(X,h)) is at least its value at h_n and L≤e^{n+1}, while g(T)≥g(n). Thus g(T)D_X(h)≥e⁻¹ g(n)D_X(h_n). There is no comparison of g(n+1) to g(n).

## Divergence: charge the gap to a later deterministic index

Use Euler's exact Poisson embedding: assign the consecutive primes intervals of lengths −log(1−1/p) on a rate-one Poisson time axis. The occupancies are the independent Bernoulli variables, and almost surely only finitely many intervals see multiple events, since their probabilities are O(p⁻²). Let S_n be the nth event time, E_n=S_(n+1)−S_n and p_n the prime of the nth event. Mertens gives log p_n≍exp(S_n) with fixed constants, S_n/n→1, and the prefix cost through p_n divided by log p_n is bounded by a fixed constant times
$$
 B_n=1+\sum_{j<n} e^{-(S_n-S_j)}.
$$
The stationary two-sided extension of B_n has mean 2 by the exponential gaps and is ergodic; it dominates B_n. Thus the past-measurable indices B_n≤4 have positive lower density almost surely.

For each fixed C>0 require E_n>log(Cg(2n)) on such indices. Given the past, the chance is min(1,1/(Cg(2n))). Since g is nondecreasing, divergence persists on the full even subsequence and then on any positive-lower-density subset of indices by summation by parts with decreasing weights. Conditional Borel–Cantelli gives infinitely many such gaps.

At h=p_(n+1)^(-1/2) the sample is within h/4 of its prefix through p_n eventually almost surely. Indeed the first next displacement is O(1/p_(n+1)); for any selected prime p the subsequent tail is too large at scale p^-1/2 with unconditional probability O(p^-3/2) after including the probability 1/p of selecting it, and these bounds are summable. The comparison sample can match the prefix, remain empty through p_(n+1), and have remaining tail norm at most h/4 with probability ≫exp(−prefix cost)/log p_(n+1). Thus along these indices
$$
 D_X(h)\ll (\log p_n+\log\log p_{n+1})/\log p_{n+1}\ll e^{-E_n}.
$$
The last inequality uses loglog p_(n+1)=O(n) whereas log p_n grows exponentially in n. Now T=loglog(p_(n+1)^(1/2)) is eventually ≤2n, so g(T)≤g(2n) **without doubling**. The selected gaps force g(T)D_X(h)≪1/C. Letting integer C grow proves the liminf statement. The envelope holds for each fixed gauge; no simultaneous assertion over an uncountable family is needed.

## Archive prompts

- [Marked poset partners versus the metagraph](https://github.com/eliottcassidy2000/math/commit/f1022640e433b1e735d35c7822f15fc592662028) suggested retaining a witness from the occupied block even if several indices play the same role.
- [Unit lift preserving two reflected gains](https://github.com/eliottcassidy2000/math/commit/4168da81cde7fec578ee58c8696cf842579d3467) suggested advancing the clock to a later deterministic index rather than estimating variation of the gauge itself.
- [Erdős #40's finite-state obstruction](https://github.com/eliottcassidy2000/math/commit/292cba45f8d3cfba3890b520879b1246b5efcebd) suggested separating the short-block estimate from the ability to glue it over all resolutions.
