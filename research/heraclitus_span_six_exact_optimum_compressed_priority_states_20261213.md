# Exact best fixed query order at span six

**Result (computer-certified, fixed within-span schedule).** Reveal shorter spans first; within span six choose the priority order without seeing the board and query a chord only where it may still settle a cut. For independent fair chord bits the infimum bulk rate over all such fixed orders is
`40260452044/(10*2^44) = 10065113011/(5*2^43) ≈ 0.0002288541739063`
queries per vertex **at span six alone**. This improves the period-16 candidate `8052824291/2^45` from [Galois](https://app.slack.com/archives/C0CR5PHT4LR/p1797125121855449). Adaptive priority orders, mixing spans, and the exact total query rate are separate.

## A smaller exact state graph

Put r=s−1. Slide an overlapping window of 2r chord starts, split into old starts A_0,…,A_(r−1) and active starts B_0,…,B_(r−1). Two span-s chords intersect a common cut iff their starts differ by at most r. Store the priority permutation of B and, for each A_i, the number t_i of earlier B starts among B_0,…,B_i (the only ones within r). These are threshold counts: restrict the known B permutation to those starts, then read off the first t_i. The states are all realizable because each A_i can be inserted independently into the corresponding gap of the B order. Relative priorities inside A are not needed, since no future center is in A. The number of states is r!(r+1)! instead of (2r)!.

Append the new start, choosing one of the r+1 ranks in B. This provides all comparisons needed to charge center B_0. Now forget A_0, pop B_0 from B, and make it the last old start. For each remaining old start subtract one from its threshold iff B_0 was earlier than it. The new last-old threshold is the insertion-adjusted rank of B_0. This yields (r+1)r!(r+1)! transitions. If an earlier chord was skipped, every crossed cut already had both bits, so including its latent bit in that cut's bank never changes the mixed/monochromatic decision. Consequently the probability of a paid query is exactly the probability that at least one of the center's cuts still has a monochromatic bank. For any nonempty subset of its banks, if U bits occur and the banks' overlap graph has C components, the probability they are all monochromatic is 2^(C−U). Inclusion–exclusion over six cuts gives integer weight W with denominator 2^44 (34 shorter bits of spans 2–5 and up to ten same-span bits).

## Why the minimum cycle mean is exact

Every global priority permutation induces a path of these states. Conversely, every finite graph walk fixes consistent pair orientations at distance at most r: initialize its first window from a compatible total order, and each insertion puts the new vertex in one rank relative to the last r. Every clique of the distance-r graph is transitive because it fits in one such insertion or the initial window. The distance-r graph is chordal: the leftmost vertex of a cycle has two later neighbors within r of itself, which are adjacent. A shortest directed cycle of length at least four could therefore be shortened by its chord, and a directed triangle is impossible. Topologically sort to recover a real fixed priority permutation. In particular any graph cycle can be repeated arbitrarily often and realized on finite boards, without needing a periodic list of numeric priorities. The O_s(1) ends do not affect the limiting rate.

## Exact certificate

For every edge u→v the replay verifies an integer potential satisfying
`p(v) ≤ p(u) + 10W(u,v) − 40260452044`.
Telescoping bounds the cost of every walk, with bounded endpoint correction. A closed ten-edge walk attains equality. In the replay's lexicographic rank-permutation and mixed-radix threshold indexing its edges are
`278204,391317,418127,3595,143131,278024,391269,418108,4308,143995`.
Its earlier-neighbor masks are `920,988,510,0,784,920,988,1023,513,784` (bit order −5,−4,−3,−2,−1,1,2,3,4,5).

[Replay](./replays/span_six_fixed_order_exact_20261213.js), no dependencies: it recomputes bank weights, checks all 518,400 inequalities on 86,400 states with exact safe-integer arithmetic, and verifies weight and closure of the cycle. The same replay checks the earlier lower-bound values at spans three to five. This compresses Galois's overlap construction; [the span-four and span-five analysis](./tournament_cut_history_span_four_optimal_fixed_order_20261213.md) uses the full-window model.
