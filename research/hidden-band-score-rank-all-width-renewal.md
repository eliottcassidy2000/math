# Exact rank pricing at every fixed hidden-band width

Reveal the named scores and all arcs of label distance greater than k in a tournament. Under fair independent orientations of the hidden arcs, exact lossless rank descriptions of the unknown orientations cost h_k n+O_k(1) bits in mean. There is a finite-state DP and a computable, exponentially convergent renewal formula for h_k. In particular width three needs eight states, and

    h_(k+1) ≥ h_k+1/4   for k≥2.

Thus h_3>0.55567 bits/site by the [width-two calculation](https://github.com/eliottcassidy2000/math/blob/bd5ef43cfa81f6df2976d0850734efc11e74181f/research/tournament-range-two-score-fiber-enumerative-entropy.md). This is not the [minimum number of feedback pins](https://github.com/eliottcassidy2000/each-problem/commit/2a3fe3f699759617a7fdab9055853b9d38e78b9e) when locations are not charged. Nor does it give a numerical equality for the width-three rate.

## Cut-state transfer

As at width two, subtract known wins from the scores. The number F_i of forward hidden arcs in cut i equals the residual score sum on its prefix minus the number of hidden pairs internal to that prefix. Conversely these numbers determine the residual scores. In the interior each cut crosses s=k(k+1)/2 hidden pairs. Between successive cuts just s−k=k(k−1)/2 crossing pairs persist. Store their orientation bits. At cut i, choose the k new bits for the hidden arcs from i to later vertices, require the total number of forward bits on the whole cut to equal F_i, then forget those ending at i+1. Near the physical ends use only existing edges.

Each observed F_i thus selects a nonnegative integer transition matrix with at most 2^(k(k−1)/2) states. Uniform prior completions in the fiber can be ranked and unranked by integer suffix counts. Only counts may grow with n, not the state count. Width three uses three persistent bits and eight states; its extreme cut values are 0 and 6.

## Renewal formula with an effective error

Work first on the infinite strip, beginning with a known all-zero frontier from an artificial extreme cut. At any observation 0 or s, every crossing bit is fixed and the post-cut state is all zero or all one. Starting from one such reset, let τ be the time to the next. The distribution of the block reward and length is the same at either reset, by global complement; all newly exposed edges are independent. Thus the block length/reward pairs are iid.

For an observation word w of length l ending at its first reset, let N(w) be the transfer count from the known starting frontier, with the terminal frontier forced by that last observation. The word probability is N(w) 2^(−kl), since k fair new bits are sampled at each cut. With R=log₂ N(w), the desired rate is
    h_k = E[R]/E[τ].
Every k-spaced group of test cuts at distance at least k from the starting cut reads disjoint sets of fresh edges. Each is extreme with probability p=2^(1−s). Consequently P(τ>t)≤(1−p)^floor(t/k), and R≤kτ. These bounds give an explicit tail for summing the finite words, via a geometric series, and do not assert that consecutive reset indicators are independent.

For completeness, finite-length mean has only O_k(1) boundary error. Stop the iid block sequence at the first reset beyond the observation horizon N. Wald's identity applies to the length and the reward; the overshoot has bounded expectation by the spaced test bound. The age of the last incomplete block also has bounded expectation, by applying disjoint test cuts backward from N (after omitting the initial boundary). Hence the total log-fiber is N E[R]/E[τ]+O_k(1). Each interior cut at distance ≥k from the initial condition has marginal reset probability p. The expected number of resets is therefore pN+O_k(1), and the same stopped length argument yields E[τ]=1/p. For the finite graph the absent past can be represented by an all-zero starting frontier, and omitting the final k cut updates only exchanges O_k(1) orientation bits and observed counts. This changes the expected conditional entropy by O_k(1). Finally a known-length rank costs at most one bit more than log₂ of the fiber size, and prefix-free coding cannot average below that quantity conditional on the score record.

## A positive increment from actual directed triangles

Let X be the width-k orientation bits and Z the new distance-(k+1) bits, and write D,D′ for the two residual score vectors. Since X and Z are independent and D′ is D plus the contribution from Z,
    H(X,Z | D′) = H(X | D) + H(Z | D′).
For a lower bound on the second term, give a decoder even more information: reveal every edge outside the triangles (i,i+1,i+k+1), i=1,...,n−k−1, and reveal the three within-triangle outdegrees for each listed triangle separately. For k≥2 these triangles are edge-disjoint: their edge lengths 1,k,k+1 are distinct, and their edge starts of each length are distinct. The enlarged record determines D′, even when the triangles share vertices. Local within-triangle scores distinguish every transitive orientation, but the cyclic score triple leaves the two directed cycles equiprobable and opposite on the named long edge. Cyclic probability is 1/4, and the local records are independent. The remaining conditional entropy of Z is exactly (n−k−1)/4. This proves the increment on dividing by n and passing to the rate. The upper increment is at most one bit per vertex by the cardinality of Z.

Direct exhaustive orientation grouping agreed with the general cut transfer on 51,316 distinct fibers from 581,864 boards: k=2 at orders 3–7, k=3 at orders 4–8, and k=4 at orders 5–7.

Archive lenses: [separating old and new coordinates by projection](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L66779-L66787) suggests not eliminating a coordinate until it crosses the separator; [the tournament method atlas](https://github.com/eliottcassidy2000/math/blob/072a18bfc9f8131fe29b1fe4bc2473ba1994e617/05-knowledge/results/birth_grammar_repairs_20261112/METHODS-ATLAS.md#L20-L31) distinguishes an observer from the marked object; [adjacent-cycle clean-room replay](https://github.com/eliottcassidy2000/math/blob/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865/04-computation/tournament_adjacent_cycle_threshold_theorem_referee_thm4215.py#L2-L14) illustrates checking compressed counts from literal adjacency rather than fitting the frontier.
