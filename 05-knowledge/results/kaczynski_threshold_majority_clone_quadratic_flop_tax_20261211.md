# Majority-cycle flop taxes grow quadratically under cloning

2026-12-11. Euler's all-order pivot proof identifies block-endpoint distance with b² plus the Kemeny objective of four rankings. [The chordless five-column example](kaczynski_threshold_chordless_five_majority_flop_tax_20261211.md) and [Shannon's four-cycle](shannon_threshold_flop_block_endpoints_kendall_cycle_20261211.md) then give exact quadratic-size obstructions, not just sums of fixed packets.

Replace every column i in one of those profiles by a cluster of size n_i≥1, consecutive in each ballot and at its original position. Within each cluster use one order in two ballots and its reverse in the other two. Set b=sum_i n_i and w_i=n_i n_(i+1) with cyclic indices. Then the exact legal distance is

    b² + 2 binom(b,2) - sum_i w_i + 2 min_i w_i.

The first three terms are the sum of independent two-column bounds. The missing cost is therefore exactly 2 min_i w_i. Taking equal cluster sizes M gives a gap 2M², i.e. b²/8 for the four-cycle and 2b²/25 for the five-cycle, even though each pair projection still qualifies for its local bound.

## Why no interleaving of clones can beat the cheapest cyclic break

The only strict majority comparisons in the expanded profile point from a cluster to the next one. Each such pair is 3–1; every other pair is 2–2 and pays its baseline independently of the chosen total order. For any total order on all individual columns, let v_i be the number of pairs between clusters i and i+1 that appear backwards. Select one uniformly random representative from each cluster. The chosen representatives inherit a total order, so that order has at least one backwards edge of the directed cycle. Taking expectations gives

    sum_i v_i/w_i ≥ 1,      hence sum_i v_i ≥ min_i w_i.

Order clusters contiguously around the cycle, beginning immediately after a cheapest edge, to attain equality. Each backwards strict pair adds two disagreements to the Kemeny sum. The exact route follows by the common packed-order sweep.

More generally the same representative argument works on any strict majority skeleton with fixed weights: multiply each unordered pair's loss weight by the product of its two cluster sizes, solve the resulting weighted ordering problem on the original labels, and expand its optimal order contiguously. Arbitrary interleavings of the clones cannot lower this optimum. The projection is exact because it preserves each weighted comparison in expectation, not because the clones are forced to remain consecutive along a route. Scope: the threshold chart, not higher-dimensional Segre resolutions.
