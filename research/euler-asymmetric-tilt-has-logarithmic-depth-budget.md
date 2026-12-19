# A physical read can pay for a tilt only at limited depth

This strengthens the [marked branch budget](https://github.com/eliottcassidy2000/math/blob/1cffd368e4758fbc6513088787073ced7862382e/research/shannon-asymmetric-broadcast-branch-witness-budget.md), using the [tilted edge coefficient](euler-broadcast-asymmetric-adaptive-contraction.md). For a homogeneous positive binary channel, write λ=|1−p−q|>0 and ρ for the tilted maximum. Consider any adaptive transcript of m reads at depth n and a specified unread leaf. Let h_j be the log-likelihood ratio for the downstream evidence conditional on its ancestor at depth j, including only reads in that ancestor's subtree. The transition to that ancestor is tilted by exp(h_j). Uniformly over transcripts,

    |h_j| ≤ B m ρ^(n−j−1),       j < n,

with B the maximum absolute log ratio of the two entries of either original channel column. Also h_n=0 for the unread leaf.

Proof: one child log likelihood t transports to its parent as
```
g(t)=log((q+(1−q)e^t)/((1−p)+pe^t)).
```
This map has derivative bounded in magnitude by ρ and g(0)=0. On reading a single leaf, its own infinite log-likelihood becomes a finite message of absolute size at most B across the first edge. Above that edge, unchanged siblings contribute the same additive fields in both recursions, so every further edge contracts the increment by at most ρ. Insert the m observed leaf values one at a time and telescope; choices under an adaptive policy impose no extra evidence once the transcript and random coins are fixed.

In particular, every fixed-size nonzero tilt lies within O(log(m+1)) of the bottom: m marks do not even allow sizable tilts across m levels. More explicitly, set L=ceil(log_(1/ρ)(m+1)). For j with n−j−1≥L, the absolute log distortion of the row TV relative to λ is bounded by |h_j|: the derivative of its log with respect to h_j is one minus the sum of two tilted probabilities, so it is in [−1,1]. Sum the geometric tail to get at most B/(1−ρ) log distortion. The other at most L+1 transitions contribute factors at most ρ/λ apiece, and the final edge contributes exactly λ. The resulting conditional row TV is at most

    exp(B/(1−ρ)) λ^n (ρ/λ)^min(n−1,L).

Thus every subexponential transcript still yields single-next-read influence at most λ^n times a subexponential factor. The assertion holds for every history, not merely typical ones. This is not a sharp lower bound on the entire adaptive detection budget, where exponentially long histories remain in play.
