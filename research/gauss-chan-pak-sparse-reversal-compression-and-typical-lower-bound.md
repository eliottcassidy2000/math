# A logarithmic vertex budget for sparse reversed-arc Chan–Pak constructions

This extends the [two-chord census](https://github.com/eliottcassidy2000/math/commit/4aa7733007bc926ec7114d6bc74b737620fc3fd4) beyond fixed numbers of backward arcs. All logarithms in the final asymptotic are natural. The feedback-arc number is the minimum number of backward arcs over all linear orders of the vertices.

**Compression theorem.** If T has H Hamilton paths and feedback-arc number at most k, removing its singleton strongly connected components preserves H and leaves at most 2k+floor(log₂ H) vertices. No condition of self-converseness is needed. In particular the number of possible values H≤X in this class is at most

    1 + O((k+1)^2) · binom(2k²,k) · binom(floor(log₂ X)+2k,2k).

For each fixed ε∈(0,1), at most X^(1−ε+o(1)) integers up to X are realized with at most (1−ε)log X/log log X backward arcs. Thus this sparse range cannot cover a positive proportion of the odd targets, or even a positive proportion of the primes. Nothing here rules out any particular integer for an unrestricted construction.

## Why every unmarked vertex costs one bit in the full count

Order T with at most k backward arcs. Hamilton paths concatenate the strongly connected components in their unique forward order, so deleting every singleton component does not change H. Restrict the original ordering to the retained tournament, and mark the endpoints of all surviving backward arcs. An unmarked vertex must lie strictly inside a backward interval: otherwise the cut immediately before it and the cut immediately after it are both uniformly forward. This would make its component a singleton.

Select a *minimum-cardinality* subcollection of backward intervals covering all unmarked vertices. No two selected arcs can have a common left endpoint or a common right endpoint, as one of their intervals would be redundant. On their marked endpoints the chosen chords therefore form a disjoint union of paths: each vertex has at most one neighbor on either side, and traversing from the leftmost to the rightmost endpoint strictly increases. The union of intervals of one such path is its entire span.

Assign each unmarked vertex to just one selected path spanning it. Consider a selected path with t arcs and g assigned unmarked vertices. Travel down all its backward arcs, from the right endpoint to the left endpoint, then back up through any chosen subset of the g assigned vertices in increasing order. The two boundary comparisons and every comparison within a nonempty chosen subset are forward, because those vertices are unmarked. This produces an odd directed cycle exactly when the subset size has parity t. For even t the empty subset also works: then t≥2 and the outermost chord cannot itself be backward. If it were backward, replacing the t selected arcs by that one interval would contradict minimum cardinality of the cover. For odd t the subset must be odd and is already nonempty.

For g≥1 this gives exactly 2^(g−1) different odd cycles for that path. Across distinct selected paths their vertex pools are disjoint, even if their spans overlap. The [Grinberg–Stanley cycle expansion](https://arxiv.org/html/2307.05569#S7) contributes weight 2 per cycle in any vertex-disjoint packing. Reading just these paths and either no cycle or one of the distinguished cycles on each gives

    H ≥ ∏_(paths having g≥1) (1 + 2·2^(g−1)) ≥ 2^G,

where G is the total number of unmarked vertices. That proves the vertex bound. In fact the product bound keeps the entire load vector rather than just its sum.

## Count the compressed boards

There are at most 2k marked endpoints. Once ordered, the backward-edge set on them has j≤k edges, so it has at most binom(2k²,j) possible patterns. The unmarked vertices are indistinguishable except for their positions in the gaps. Their total is at most L=floor(log₂ X), so the profile bank has at most binom(L+2k,2k) elements by stars and bars. Sum over marked endpoint counts and j; each resulting board determines one H. The empty retained board gives H=1. This yields the stated bound.

For k=floor((1−ε)log X/log log X), the logarithm of the backward-pattern factor is at most k log(2ek)=(1−ε+o(1))log X. The logarithm of the profile factor is O(k log(1+L/k))=o(log X). The prime conclusion uses only that π(X) is of order X/log X. The fixed-k bound specializes to O_k((log X)^(2k−1)) if one counts just the internal gaps (no unmarked vertex can be outside all backward intervals); in particular k=2 gives the earlier cubic upper exponent. The new point is a bound that remains useful when k grows with X.
