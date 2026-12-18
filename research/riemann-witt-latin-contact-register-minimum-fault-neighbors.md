# Minimum fault neighbors of the affine-plane contact register

Use the [order-four Latin hypercube correspondence](https://github.com/eliottcassidy2000/math/blob/c3c87b08dc05726617038f3ceeea032cbb1e24a5/research/riemann-witt-four-direction-flat-latin-hypercube-correspondence.md) for a fixed four-direction plane, in a linear Hamming shore of length d. Put b=d/4 and r=b−1, so there are B=2^(b+1−log₂d) independent Latin tables of arity r. A table cell is replicated across exactly 2^b named parent addresses. Two admissible registers have exact minimum positive Hamming distance
```
2^b · 2^r = 2^(d/2−1).
```
**Equality means one table changes by a two-symbol switch on a Cartesian 2×⋯×2 subcube.** For any specified register, the number of nearest neighbors is therefore computable by six graph searches per table, one for each unordered pair of symbols. Its maximum over registers is B·6·2^(r−1). In dimension 16 this gives distance 128 and at most 48 nearest neighbors, with equality attainable.

## The small-trade proof

For two different order-four Latin tables F,G, let T be their disagreement support. A coordinate line cannot contain exactly one point of T: the two lines are both permutations and would have identical last symbols after agreeing on all other entries. Thus every line meeting T has at least two points of T. Induct in the arity: at least two slices in any fixed coordinate are nonempty, and each has size at least 2^(r−1). Equality forces exactly two slices, each an (r−1)-dimensional two-box. The line rule along the sliced axis forces their projections to coincide. Hence equality gives a Cartesian two-box.

Along each two-point line of that box, G swaps the two F symbols. The new symbol at a given cell must be independent of which coordinate line is used, so all its box neighbors have the same F symbol. The box graph is a connected bipartite cube, and the F symbols alternate between exactly two values. Conversely swapping such a two-symbol box preserves each line, so it gives a nearest neighbor. In the contact register the direction differs iff F differs, because the syndrome XOR gauge is identical for the two tables.

## Exact local count and a sharp maximum

For an unordered symbol pair {α,β}, construct the graph on table cells carrying either value. In each coordinate connect the unique α-cell and β-cell on a common coordinate line. A subset of cells may be swapped between α and β iff it is a union of components: each line forces their two occurrences to swap together or not at all. By the previous argument components have size at least 2^r, with equality exactly on a two-box. Thus the count of minimum trades for this pair is the number of size-2^r components, at most (2·4^(r−1))/2^r=2^(r−1). Add over all six pairs and all independent tables.

The upper bound is attained by taking each table to be coordinatewise sum over F₂². For any two symbols of difference h≠0, each coordinate neighbor simply adds h to that input variable. The graph on those two output symbols is then a disjoint union of literal two-boxes, all of size 2^r. This supplies equality simultaneously for every symbol pair and block.

The result sharpens the [saturated direction gap](https://github.com/eliottcassidy2000/math/blob/544b669031bacb555bdb0b20271e1e47d5728c27/research/hardy-split-witt-saturated-direction-gap-and-rigidity.md) in the fixed-plane sector: here one can count the actual nearest alternatives of a given named register, rather than just know their first possible distance. It does not classify nearest neighbors using directions outside the plane or the higher-menu hidden modes.
