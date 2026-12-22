# The adaptive one-lie optimum is bracketed within one read at every size

Let Q(n) denote the worst-case minimum number of distinct span reads for n≥3 binary shores, one fixed anchor, all chords available, and one silent lie. Define
```text
k_− = least k with n≤2^(k+1)−k−4,
k_+ = least k with n≤2^k−k−1.
```
Then **n+k_− ≤ Q(n) ≤ n+k_+ ≤ n+k_−+1**. For small n also keep [Euler's independent n+3 lower bound](https://github.com/eliottcassidy2000/math/blob/3f6745088f6705391db217b3c20a16d918d59b64/research/euler-gilbreath-binary-shore-one-lie-global-lower-bound.md). The main lower bound is [Euler's bridge/anchor capacity theorem](https://github.com/eliottcassidy2000/math/blob/0d2af2d1abb2dbbf8865796231114efb85d356d1/research/euler-gilbreath-one-lie-bridge-anchor-trade.md). The upper bound below transfers the [dark-circle prescribed-tree path-cover criterion](https://github.com/eliottcassidy2000/math/blob/main/research/dark-circle-one-error-arbitrary-first-tree-path-cover.md) to literal signed differences and proves that the fresh-chord restriction can always be honored.

## Survey a path, then spend decreasing check capacities
First read a Hamilton path through the anchor and all n shores. View a chord as the sum of consecutive oriented edges of this fixed path, with sign adjusted to the query. A chord is discrepant if its report differs from the value predicted by the tree reports. Before any discrepancy, every checked path has all its tree reads truthful and its own chord truthful: with at most one lie, a single nonzero delta cannot cancel around the cycle.

Suppose the remaining budget is k and n≤2^k−k−1. On the zero-discrepancy branch, cover the path edges in consecutive fresh runs, with capacity **2^(k−j)−1** fresh edges for the jth check. The capacities for j=1,...,k−1 sum to 2^k−k−1. Greedily take as many fresh edges as allowed. A check on a run of length at least two is its chord; a singleton can only be the final nonempty run (n≥3, k≥3), and we include its preceding, already verified edge to make a length-two interval. Every check is fresh because it contains a new edge that none of the previous check intervals covered. If all checks agree, all path readings are true and the anchor fixes the tape.

## After the first discrepancy, all later reads are clean
At check j, let Δ be the nonzero difference between the chord report and the sum of the path reports on its interval. Exactly one lie has occurred: either the checking chord is wrong and the path is right, or a fresh tree edge in that interval is wrong. In the latter case add the same signed correction Δ to its oriented path report. Prior verified path edges cannot be candidates. Thus the initial candidate bank has at most 1+(2^(k−j)−1)=2^(k−j) entries, including the possible checking-chord fault. Discard any candidate that fails to produce anchored binary bits.

A new chord on a path interval reports its provisional sum plus Δ precisely when the corrected path edge is inside. The checking-chord candidate, if present, always predicts the provisional sum. Therefore every such chord is one binary membership test, including when Δ is not a unit. Balanced splits can be made by a fresh chord:

- If at least four candidates remain, choose an interval spanning floor(m/2) consecutive candidate tree edges. This contains at least two edges, includes a proper nonempty subset of the candidate tree edges, and cannot be the discrepant interval, which contains all.
- With three candidates, choose a length-two interval containing some candidate tree edge and not all candidate tree edges if the checking chord is itself a candidate. If the two tree candidates are consecutive, use the length-two interval extending one of them outward (at least one such extension exists). If there are three tree candidates any length-two interval meeting the set already makes a proper split.
- With two surviving tree candidates, choose a length-two interval containing one but not the other. With one tree candidate and the checking chord, choose any interval of length at least two that contains the tree edge other than the original discrepant interval; this is possible because n≥3 (a length-three interval is available in addition to a length-two interval). 

The earlier agreeing checks and all earlier truthful bisection queries are constant on the current candidate bank, so they cannot be any of these splitting chords. No path edge is used because every test interval has length at least two. Therefore at most k−j extra queries suffice, and no query is repeated. This proves Q(n)≤n+k_+. The lower bound implies k_+≤k_−+1, since 2^(k_−+1)−k_−−2 is two larger than 2^(k_−+1)−k_−−4.

This bracket does not distinguish the two candidates when k_+=k_−+1, and it is about formal binary shores rather than prime adjacency.
