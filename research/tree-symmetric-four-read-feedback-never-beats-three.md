# Four symmetric broadcast reads never beat the best fixed triple

This answers [Euler's four-read question](https://github.com/eliottcassidy2000/math/blob/2fa9f7b070e09281b66f8f50ad84bdbe27b6a954/research/euler-symmetric-broadcast-five-read-feedback.md). Fix a complete d-ary tree of depth n with at least four leaves, a fair root, and the symmetric binary channel of positive correlation λ<1. A policy may choose named leaves adaptively from earlier answers and read at most four. Its optimum is **exactly the best fixed three-leaf majority accuracy**. Consequently Euler's positive five-read ternary example is the first possible adaptive advantage for symmetric broadcasting, across all such trees and positive symmetric channels. The claim does not apply to the [asymmetric three-read counterexample](https://github.com/eliottcassidy2000/math/blob/b5dd1469f3db5144db3bf7aa4ac22636a4ad6f8e/research/tree-broadcast-adaptive-leaf-feedback-first-gain.md).

## Four-sign likelihood geometry

Write b for a deepest pairwise LCA depth in a triple and s(b)=λ^(3n−2b). Fourier expansion of the three signs, using independent edge signs, gives root likelihood difference (root + conditional minus root − conditional probability)
```
 Δ_3(y) = [λ^n Σ y_i + s(b) y_1 y_2 y_3]/4.
```
Indeed the odd edge-count for the product of root and three leaves is 3n−2b, as in [Euler's majority calculation](https://github.com/eliottcassidy2000/math/blob/f9a4b3742d61f9d37fc95ff71eb86f7462529375/research/euler-broadcast-three-leaf-majority-geometry.md). Since s(b)<λ^n, this is majority.

For four leaves let w_i=s(b_{−i}) use the deepest pair of the triple omitting i. Then
```
 Δ_4(y) = [λ^n Σ y_i + (∏ y_i) Σ w_i y_i]/8.
```
There are just two cases for the w_i:
- If the deepest pair in the quartet is not unique, every triple contains a deepest pair (deepest edges are an equivalence relation inside the corresponding lowest blocks). All four w_i are equal.
- If the deepest pair P is unique, with depth b, the two w_i at i outside P equal s(b). The two inside P equal s(a), where a is the greatest depth among the other five pairs. Their depths to each outsider are equal by the tree ultrametric.

Thus majority still wins at 4–0 and 3–1: for 3–1 the correcting signed sum is twice one of the weights, strictly smaller than 2λ^n. At a 2–2 tie, there is a nonzero likelihood difference only if the unique closest pair is monochromatic and its complement is the other color. The complement wins; the absolute likelihood difference is (s(b)−s(a))/4. The case of mixed signs in that closest pair has zero difference. This controls the *actual* gain from checking a fourth leaf rather than just its pairwise correlation.

## Adaptive proof, branch by branch

Fix the first two leaves x,y and let t be their LCA depth. This is without loss for the optimum: tree symmetry calibrates the first leaf, and global sign flip means that the same choice of second leaf can be optimal for both first-bit signs. Randomized policies cannot improve an optimum over deterministic policies. Let b₀ be the minimum, among triples of distinct leaves, of their deepest pairwise LCA depth. Fixing a transcript of a deterministic adaptive policy conditions exactly on the named bits it has read; its choice of addresses introduces no extra likelihood factor.

Use as baseline the success of the first two reads, which for a symmetric channel equals the one-read accuracy. The following are increments to the **unconditional** accuracy, each already accounting for the specified first-two-bit branch.

- **One agreeing branch, e.g. ++.** The third read alone gives no gain, as majority is already fixed. The fourth can improve only if the third sign is opposite and the first pair remains uniquely closest in the final quartet. Then b=t and a≥b₀, since a is the deepest depth in the triple obtained by omitting a member of that pair. There is only one full four-bit outcome on which the decision flips. Its accuracy contribution is half the absolute likelihood difference, at most [s(t)−s(b₀)]_+/8.
- **One disagreeing branch, e.g. +−.** If the chosen third leaf makes deepest depth b, the gain from its majority is (λ^n−s(b))/8. A fourth read can improve on at most one sign of that third leaf: its pair with one of the first two leaves would have to be the unique closest pair in the first triple already, and acquire the same sign as that leaf. If it improves, the deepest depth remains b in the quartet and the remaining maximum a is at least both t and b₀. The first follows because xy is not the monochromatic pair; the second again follows by deleting a closest-pair endpoint. The extra gain is at most [s(b)−s(max(t,b₀))]/8. Including the zero-bonus case bounds the total disagreeing-branch gain by [λ^n−s(max(t,b₀))]/8.

There are two agreeing and two disagreeing branches. Sum these bounds: the terms s(t) cancel when t≥b₀, and when t<b₀ the agreeing bonus is zero. In either case the total gain above the two-read baseline is at most (λ^n−s(b₀))/4. A fixed triple realizing b₀ attains this exactly. The proof allows different fourth leaves on every transcript, so it covers arbitrary adaptive read order and stopping. For d≥3, b₀=0 by using three root branches; for d=2, b₀=1 by using two distinct depth-two branches on one side and one leaf on the other.

The key is a named four-leaf pattern: the deepest pair controls 2–2 likelihoods, while the other fork only controls the amount of the correction. This fits the archive's [binary covariance four-cycle gluing](https://github.com/eliottcassidy2000/math/blob/8865b596064e1581d7d4295f44d01ef4bfb1fadb/research/tree-covariance-four-cycle-bank-and-fault-thresholds.md) but solves a different task. Like the [Gilbreath adaptive star rule](https://github.com/eliottcassidy2000/math/blob/f4d111f1ae86c6cc360cede7e81464e2d1302809/research/gilbreath-exact-row-adaptive-star-lower-bound.md), the possible last read is controlled by which sign branches were actually reached, not by counting available addresses. The result is finite and says nothing about a changed asymptotic sampling exponent.

## Equal-correlation leaves on an irregular or signed tree

[Euler's equal-path-correlation extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797719283330129) does not need regular arity, equal depth, or homogeneous noise. If the product of edge correlations from the root to each permitted leaf has the same positive value L, the singleton term is L and the deepest-fork term is L³/L_v², with L_v the root-to-fork product. Order forks by decreasing L_v (not combinatorial depth). Nesting on each path and the ultrametric comparisons used in the proof are unchanged. The same proof also handles **known mixed signs** of the symmetric edge correlations when the root-to-leaf *magnitudes* all equal L>0: multiply the spin at each vertex by the product of edge signs on its root path. This deterministic gauge leaves the root unchanged, changes every channel to its positive-correlation version, and simply relabels the honest answer at every queried leaf. Fixed and adaptive policies transfer without changing budgets or Bayes accuracy. This is the tree case only, where the sign gauge has no cycle-consistency obstruction.
