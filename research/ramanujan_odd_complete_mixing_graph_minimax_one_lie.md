# The odd complete mixing graph: exact one-lie minimax budget

In the named-edge model of the [even-order proof](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md), an unknown edge set in K_n has prescribed mod-2 boundary. A query asks for one named edge; at most one answer is flipped. Let E=binom(n,2) and n=2m+1≥3.

**Exact answer:** E−m+1 for n=3 and for every odd n≥11; E−m+2 for n=5,7,9. No repeated probes are needed for these upper bounds.

## Why component splits find an erroneous endpoint

Keep the unqueried graph a disjoint union of cliques during a screening stage. Split a clique into two nonempty groups by reading every edge across the cut. The boundary residual on a group is its known boundary sum minus the sum of read incident edges, in F2. If there has been no detected error before the split, a lie in its newly read cut makes exactly those two children odd. A previous lie on a read edge cannot have been hidden: every read edge joins different current cliques, and one lie changes the residual in precisely its two endpoint cliques. Thus if both children are odd the lie is spent, and one erroneous endpoint lies in each. This is the only error case.

In a clique of size a with one erroneous endpoint, balanced splits can isolate that vertex in at most ceil(log₂ a) splits. Every new response is truthful, and exactly one child has odd residual. Locate both endpoints this way and correct their already read edge. Finally read all remaining clique edges except a spanning tree in each clique; parity reconstructs the tree edges by leaf removal.

The accounting is by **number of components**, not by length of the screening cut. If the first error is detected in a split with children of sizes a,b and the partition just after the split has c components, the entire run (including tree completion) costs at most

    E − n + c + ceil(log₂ a) + ceil(log₂ b).

No extra probe is charged for flipping the discovered response in memory. This is a clique-partition analogue of the older [interval-XOR endpoint approach](ramanujan_gilbreath_singleton_apex_adaptive_interval_xor_one_lie_20261215.md), not the fixed perfect-matching decoder. Standard [search-with-errors](https://doi.org/10.1016/S0304-3975(01)00303-6) weights give the lower bound below but do not supply named-edge separator queries.

## The odd-order schedule

Start by splitting off a triple, leaving an even clique of size n−3. Split that even clique by successively detaching pairs; keep the triple intact until the end, then split it into a pair and a singleton. On a clean transcript the resulting omitted matching saves m edges; the known boundary determines them without another probe.

The target E−m+1 is met if c+ceil(log₂ a)+ceil(log₂ b)≤m+2 at each scheduled split. At the first split this is equivalent to 2+ceil(log₂(n−3))≤m, true at n=11 and preserved by every increment of two. In a later even split of a clique of size 2s into 2 and 2s−2, the component count right after the split is m+2−s. The needed inequality 1+ceil(log₂(2s−2))≤s holds for s≥2 by 2s−2≤2^(s−1). In the final triple split c=m+1 and the log sum is one. This proves the upper bound for all n≥11.

An all-zero-boundary replay (translation by the true graph reduces any feasible boundary to it for this analysis) tested a lie at every screening position for each of n=11,13,15,31. The clean/worst costs were 50/51,72/73,98/99,450/451. The proof does not depend on those finite checks.

## Matching lower bounds and the three exceptions

The [even-order proof's prefix lemma](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md#optimal-lower-bound-for-even-order) supplies E−m+1 for any odd n: with one query left on a truthful transcript all cycles have query weight at least two, and that costs at least E−m queries even with repeats. For n=5,7,9 use the stronger transcript count. The cycle-space affine fiber has 2^(E−n+1) elements. On a depth-T binary decision tree, after padding early stops with dummy read queries, each underlying graph has T+1 distinct feasible response strings (truth, or a lie at any one index). Different graphs cannot share them in a correct strategy. Thus T+1≤2^(T−E+n−1) is necessary. At T=E−m+1 the three inequalities are 10≤8, 20≤16, 34≤32, all false. The fixed matching with up to two follow-ups from the source gives the upper bound E−m+2. At n=3 one can simply query the three bits and majority-decode between the two complementary boundary-compatible graphs.

This is an exact graph query result. It does not identify physical coordinates of an arbitrary Bott lift or certify an absolute-shtuka transport.
