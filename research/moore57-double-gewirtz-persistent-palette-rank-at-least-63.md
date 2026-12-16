# Double-Gewirtz Moore edge grids have reshuffle rank at least 63

**Conditional.** This improves the [ranks 55 and 56 exclusion and 40 persistent color ceiling](https://github.com/eliottcassidy2000/math/blob/ce48304198740cfda70288e60b19e69bec5e41a6/research/moore57-double-gewirtz-excludes-ranks-55-and-56.md). The new palette inequality itself does not need Gewirtz or a spectral hypothesis. The final rank obstruction needs both Gewirtz marks. It does not decide Moore graph existence.

## A palette cannot lose more than two persistent colors per extra rank

Let a family of partitions of a finite set have q equal-size parts in each partition. Take all part indicators as vectors over any field K. If their combined rank is q+t, **at least q−2t parts of the first partition occur unchanged in every partition**.

Start from the span of the first partition and adjoin the indicators of the other partitions one partition at a time. Before a step, call a part of the first partition untouched if it has occurred unchanged in every partition seen so far. Suppose k of those parts are first split at this step. All old vectors are constant on each of the k selected parts. Restrict to their union and quotient by the subspace of functions constant separately on each selected part; this kills the entire old span.

Make a bipartite graph whose left vertices are the k newly split original parts, whose right vertices are the parts of the new partition meeting their union, and whose edges mean nonempty intersection. In a component with a left vertices and b right vertices, the new indicator coefficients are killed by the quotient precisely if all b coefficients in that component are equal: each selected original part imposes equality along its incident edges. So the new-image rank on that component is b−1 over any field. Equal part sizes imply b≥a because the b right parts cover the a disjoint left parts in the component. Each of those left parts is split, so when a=1 we also have b≥2. Therefore every component contributes at least a/2 to the rank increase. Summing across components and then across steps gives at most 2t original parts ever split. The bound is sharp as a partition lemma: independently swap one point between each of t disjoint pairs of base parts (of size at least two), one partition per swap.

## Apply this to a hypothetical Moore edge

Reshape the edge-grid adjacency with ordered row pairs as matrix rows and ordered column pairs as matrix columns. The 55 row vectors belonging to one grid-row star form a partition of the 56·55 ordered distinct column pairs into equal parts of size 56. Thus at reshuffle rank r the initial palette has at least 55−2(r−55) persistent colors. At a double-Gewirtz edge, the marked-displacement and product-cycle argument allows at most 40. It follows that 55−2(r−55)≤40, i.e. **r≥63 over every field.**

At rank 63 the number of persistent colors is 39 or 40, and the palette-level counting inequality uses at least 15 of the maximum 16 losses permitted by the rank surplus. This sharply confines next cases, rather than implying rank 63 is attainable. The rank refers to the reshape, not to the adjacency matrix itself.
