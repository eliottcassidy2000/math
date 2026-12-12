# Sharp finite-noise correction exponents for fixed-batch Rule 30 readout

In the width-first stationary equal-noise adjacent-OR mask model of [Littlewood](https://github.com/eliottcassidy2000/math/commit/fa980bb47fb6c2a511e4c320c735c71325fc4cb4), for every fixed b>=3 the optimal literal read density is

    1/3 + Theta_b(delta^((b-2)/(b-1))).

In this statement the lower bound applies to the width liminf and the upper bound to the width limsup; no separate claim about existence of the width limit is necessary. The upper bound is the [productive-pilot construction](https://github.com/eliottcassidy2000/math/commit/e178e00350afe8c8e19d451600c6d1bf0faf8a2a). The lower bound is new. In fact the proof gives an order-one lower gap for b=2, where the exact small-noise value is already known. No sharp multiplicative constant is claimed.

## A hidden slip is a uniform threshold

Cut into consecutive blocks of 3m sites with m on the order of 1/delta. Consider a block which starts immediately after pair 11, has exactly one deviation, and has that deviation at the first site of one of its m three-site cells. With initial 11 and zero earlier deviations, the nominal triple is 011. The deviation replaces the would-be zero by a one, delaying the phase, and after it all triples are 101. The two forms both give an all-one adjacent-OR mask throughout. Their third site is always one, and the only zero in each cell moves from the first site to the second at the unknown threshold cell. The end pair is 01 regardless of threshold. Conditional on this event, the threshold is uniform on the m cells: each location has likelihood delta(1-delta)^(3m-1). The event has probability bounded below by a positive constant as delta tends to zero, including the stationary probability of the start pair. The mask condition at any immediately exterior edge is the same for every threshold.

For a lower bound within one such block, reveal which event occurred, the endpoint pairs and the complete exterior row to the query planner, but not the location. This makes the threshold exactly uniform even conditional on the exterior, by the memory-two factorization and the unchanged endpoint pair. The original protocol is admissible in this relaxed planning game: answers to all its exterior literal queries can simply be simulated. The oracle does **not** change which sites a literal exact protocol must cover. In particular, in an all-one mask segment, after the penultimate batch, each site not literally read or adjacent to a read zero is mandatory in the last batch. For two possible completions of the real transcript, set all still free sites to one, then toggle just that site to zero. The noisy input has full support, so both completions must be handled; the original protocol does not get to assume the special event for its correctness. Interior sites in our lower bound are kept at least one site from the block boundary. We may relax all other coverage constraints.

## Paid queries in a threshold block

Charge just queries whose actual bit is one. Call the first or second site of a cell useful: testing it cuts the candidate thresholds at that cell, and either orientation costs a one with probability at least the smaller of the two posterior side probabilities. The third site is uninformative. Conditional on any replies, the candidate thresholds still form an interval and are uniform there. Strictly inside any residual interval no useful site has yet been queried: its response would have cut that interval. Previously queried third sites are ones and cannot determine a neighbor. Trimming a bounded endpoint strip removes any possibility of earlier read zeros outside the residual interval determining an interior site.

Let F_r(n) be the infimum of conditional expected remaining paid queries in this game with n consecutive candidate thresholds and r rounds. We prove, uniformly under the preceding residual-interval condition, that

    F_r(n) >= c_r n^(1/(r-1)) - K_r,  r>=2,

for positive constants c_r and finite K_r independent of n. Reading extra outside bits does not help; including them can only increase cost.

For r=2, look at the central half of the candidate cells, trimmed by a constant. A useful query there in the penultimate round has probability bounded below of returning a one. If there are a linear number, the bound follows from that round alone. Otherwise, each central cell has an actual one among its two useful sites, none of these were queried before the penultimate round, and all but at most three per new local query (and a bounded boundary count) are still unread and unpinned. Those ones must be read in the final batch. This gives a linear lower bound in both cases.

For r>=3, let q be the number of distinct useful cuts in the middle half made by the current batch. Its expected paid cost is at least c q. Condition additionally on the threshold being in that middle half (an event of probability bounded below), and even tell the planner this after the current batch. The first-round replies now divide that half into at most q+1 consecutive intervals, of sizes n_i with sum comparable to n. On each interval the residual condition still holds. By induction and convexity, the remaining expected paid cost, averaged over the original uniform threshold, is at least

    c'_r (n/(q+1))^(1/(r-2)) - K'_r,

since the conditional weight of an interval is proportional to n_i. Balancing q against this term gives order n^(1/(r-1)) (for example split according to whether q+1 is above or below that scale). Randomization makes no difference to these conditional lower bounds. This proves the claim.

## Summing the block charges

On any input, every actual zero not incident to a zero mask edge must be queried: otherwise turning it to one preserves the entire mask and every literal reply. The expected number of exempt zeros is at most twice the anchor count, O(delta w), and expected total zeros are w(1/3+O(delta)). This baseline counts only zero answers, so the paid-one block charges are disjoint from it. Linearity of expectation over disjoint blocks, the positive special-block probability, and the threshold bound with r=b imply an additional density at least

    c_b m^(1/(b-1))/m - O_b(1/m)
      = c'_b delta^((b-2)/(b-1)) - O_b(delta).

For fixed b>=3 the main term dominates the linear errors. For a cyclic row one may cut a seam first; the width-first stationary limit gives the same block probabilities (a fixed block at fixed delta), and the bounded seam loss vanishes. The argument proves a sharp exponent in the stochastic model, not a statement about the deterministic single-seed Rule 30 orbit.
