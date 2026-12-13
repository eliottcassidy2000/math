# Four freely writable bits per arriving vertex, without losing chronology

**Exact theorem (finite-state proof).** Start with the forward tournament on a finite chain or on the nonnegative integers. At distances in a fixed set D, allow arbitrary arc directions. For k = 1, 2, 3, 4, there is a k-element set D for which the unlabelled tournament determines the chronological order uniquely. The smallest possible largest distance is 2k+1 in each of these four cases. The winning sets are {3}, {4,5}, {5,6,7}, and {6,7,8,9}. This extends [Euclid's one-slot distance-three construction](https://github.com/eliottcassidy2000/abstract-structures/blob/592b1ac0f924f50d96ca5fb0071d18917bd0956f/rule-30/distance-three-chronology.md).

Four bits fit into a single added vertex after its ninth predecessor exists. Earlier payload and intrinsic localization of a finite row block inside a larger scaffold are separate questions. This does not solve the optimal all-times Rule 30 tower.

## Step 1: reduce all histories to a bounded permutation

Two linear orders can support the same tournament if and only if every pair that they order oppositely has distance in D in at least one of them. Necessity is immediate. Conversely, pick a forced direction wherever at least one order forces one (they agree if both force); otherwise assign the arc freely. This works on finite and countable chains.

For any candidate order on such a tournament, the indegree of the vertex at position i is i+e with |e|≤k: at most k arcs from earlier vertices can be missing and at most k arcs from later vertices can be present. In particular the indegree is finite on the one-sided infinite chain. Comparing two valid orders on the same tournament bounds the displacement of every label by B=2k. This argument applies to a common tournament, whose existence is equivalent to the inversion test above. We can thus name the first order 0,1,…, and search for a second one of bounded displacement.

## Step 2: close a finite graph, not just a finite prefix search

At cut t, record the recent min(t,2B) displacements d_j = (label placed at position j) − j, record min(t,B), and one flag for whether any nonzero displacement has occurred. To extend, choose d in [−min(t,B),B]. If an earlier recent index is at gap g from t, its label minus the new label is Δ=d_j−d−g. A zero duplicates a label; a positive Δ is an inversion, legal exactly when Δ or g lies in D. Pairs farther back cannot duplicate or invert by the displacement bound. At this step require that label t−B, if nonnegative, has appeared, as this is its final possible position.

A finite run can terminate if every used label is below t. It suffices to check recent labels, by bounded displacement. Then the t nonnegative distinct labels form exactly the desired length-t prefix permutation. A one-sided infinite run is a bijection by the label-expiry check. Hence a bad terminal state is a finite counterexample and a reachable directed cycle in the bad states is an infinite one. Conversely every counterexample gives the corresponding path in this state graph, since the transition and stop tests depend on precisely the recorded information.

[Standalone replay](replay.js) enumerates 22, 525, 15,345 and 601,184 states for the four sets. None has a bad terminal or bad cycle. The replay finds cycles by removing every vertex of indegree zero within the bad subgraph, and checks both the commuting order criterion and the lower-bound cover below.

## Step 3: prove all four lower bounds

Short obstruction sets (each verified with an explicit second ordering in the replay) are
`{1}, {2}, {3,4}, {3,5}, {4,5,6}, {4,5,7}, {3,6,7,8}, {4,6,7,8}, {5,6,7,8}`.
Every k-subset of {1,…,2k} for 1≤k≤4 contains one of them, and adding allowed slots cannot destroy an ambiguity. For example, {3,6,7,8} fails on the ten labels ordered 2,3,7,0,4,5,8,9,1,6, against the increasing order. This establishes sharpness within the fixed-distance model.

For any k the consecutive block {k+1,…,2k} already fails by rotating a chain of length 2k+1 one step: an inverted pair has distances summing to 2k+1 so at least one lies in the allowed block. The four computations suggest that shifting that entire block up one, to {k+2,…,2k+1}, works at every k. No general optimality at k>4 is claimed here.

## General bound without computing any states

If D={d₁<⋯<dₖ} with dⱼ≥2k+2j for every j, both kinds of order are unique. Indeed any nonidentity relative order reverses some originally adjacent labels i and i+1, which must then have new distance dⱼ because 1 is not allowed. Each of the dⱼ−1 intervening labels lies outside this original adjacent pair. If its inversion against the relevant endpoint has allowed original distance, there are at most k possibilities on each side. Otherwise that inversion must have one of the j−1 shorter allowed candidate distances from the relevant endpoint, giving at most j−1 slots on each side. Thus dⱼ−1≤2k+2j−2, a contradiction.

Taking dⱼ=2k+2j gives exactly k(n−3k−1) independent arc bits if n≥4k, since distance dⱼ has n−dⱼ arc slots. For growing finite chains take k nearest to (n−1)/6, giving n²/12+O(n) freely chosen bits in pairwise nonisomorphic tournaments with the same fixed chronology rule.
