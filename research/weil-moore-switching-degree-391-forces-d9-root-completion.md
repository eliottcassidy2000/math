# Degree 391 would force a D₉ root configuration that completes all nine planes

Conditional on the degree-57 Moore graph and a maximum 400-coclique. [Hardy's unit-deficit argument](https://github.com/eliottcassidy2000/math/blob/9980448ce2fcc0ee6af3f77807c8dcaa5c9a9df6/research/hardy-moore-switching-degree-eight-gap.md) leaves 391 as the first possible degree below 400 in the closest-coclique graph. It too is impossible. A non-star component therefore has maximum degree **at most 390**. The argument realizes the norm-two deficit rows as positive-sum roots from D₉; the nine vertex stars of their index graph give actual missing planes.

## Deficiency at a line

Take the complete list of actual switching planes in the coclique's 2-(400,8,1) design, suppose its length is 391, and use the preceding paper's positive semidefinite deficiency Gram K=49I+8J−BᵀB. Its rank is 9 (the listed plane rows have Gram 49I+8J and the complementary H-metric projector has rank 400−391). Its diagonal a_p is the point deficiency, never one. Every off-diagonal entry K_pq is the deficiency b_ℓ=8−(number of listed planes through ℓ) of the design line ℓ=pq. The moment and line identities are
```
Σ_p a_p=513,    Σ_ℓ b_ℓ=513,    Σ_ℓ b_ℓ(b_ℓ−1)=72,
Σ_(p∈ℓ) a_p=9+7b_ℓ.
```
For line moments, the 391 lists of 57 lines meet pairwise in one line, so the degree and squared-degree sums on the 2850 lines are 57·391 and 56·391+391². Substitution gives the displayed deficits. For the last identity, a listed plane meets any line in one or eight points. The count of plane–point incidences on a line is 391+7(8−b_ℓ).

A line of deficit one exists from the line moments, and all its eight points have deficiency two: positivity and K_pq=1 give a_p>0, which together with no unit deficiency gives a_p≥2; the line sum is 16. For a point p of deficiency two, the Gram identity K²=49K+8aaᵀ and K1=57a give
```
Σ_(ℓ through p) b_ℓ=16,       Σ_(ℓ through p) b_ℓ²=18.
```
Here each off-diagonal value on the line through p occurs seven times. Hence there is one line of deficit two and fourteen of deficit one through p. In particular each norm-two row has 98 dot-one neighbors, all of deficiency two.

## Recognize the root configuration without a classification theorem

Realize K as a Gram in ℝ⁹. Take the eight norm-two vectors β_i on one deficit-one line. Their Gram is I+J. Any other norm-two vector having dot product two with one of them equals that β_i, by equality in Cauchy–Schwarz. If it equals none, all eight pairings lie in {0,1}. For the corresponding point off the chosen line, the sum of its eight K-entries there is 9−7b, where b counts listed planes containing that point and the line. Indeed the corresponding H-row sum is 64 and each of the 55 listed planes through the point meets the line once or eight times. With the sum in [0,8], it must be 2.

Thus each new norm-two vector pairs by one with exactly a two-subset I of the eight β's. Its projection onto their span has squared length 2−4/9, so its orthogonal component is one of the two choices of length 2/3 in dimension one. Two new vectors with opposite choices would have dot product |I∩J|−8/9, contrary to integrality. Hence all have the same choice. Their mutual dot products are |I∩J|, and each two-subset describes at most one vector. Up to a common isometry, the entire norm-two inventory is a multiset of vectors e_i+e_j for distinct i,j in {0,…,8}, with β_i=e₀+e_i. This is the positive-sum D₉ root chart; no Dynkin classification is used in deriving it.

## Complete the missing planes

Think of each distinct root as an edge ij of a graph on the nine coordinate labels, with multiplicity equal to the number of design points giving that root. Its multiplicity is at most eight: all other points equal to p's vector lie on its unique deficit-two line. If only the eight β roots existed, each would see at most 7·8 dot-one neighbors, not 98. So a secondary edge exists.

Every deficit-one line consists of eight distinct pairwise dot-one roots. Eight pairwise-intersecting edges share one endpoint (the only non-star possibility has at most three edges), so such a line is a full eight-edge star. If a coordinate label is incident to two present edges, points carrying those two roots have dot product one and their design line is a full star at that label. Hence all eight possible edges at the label are present. A secondary edge activates its endpoints; then every other label has two incident edges, one to 0 and one to an activated label. Thus all 36 edges are present.

At an edge ij, fix one point p carrying that root. For each other edge ik, its points occur on distinct deficit-one lines through p centered at i, and each such line has exactly one ik point. Thus the multiplicities of ik for all k distinct from i,j are equal. Vary j, then vary i: all 36 multiplicities are one common number u. The dot-one degree is 14u=98, so u=7. There are 252 points of deficiency two and remaining total point deficiency nine.

For each edge type its seven points lie on one deficit-two line, with an eighth point having deficiency 23−2·7=9 by the line sum. The eighth point is therefore the same point p₀ for all types; every remaining point has deficiency zero. Now for each coordinate label i take p₀ together with all 56 points on its eight root types. This is a line-closed 57-set: equal-root pairs and pairs with p₀ use deficit-two lines; pairs of distinct roots at i use their full star lines. Its induced 2-(57,8,1) design is a projective plane of order seven, and p₀ plus the eight deficit-two lines show it was not in the complete listed family. By the [switch converse](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md), it gives another closest coclique. Contradiction.

The norm-two chart refines the [PG(3,7) saturation criterion](https://github.com/eliottcassidy2000/math/blob/37200778fa6c322d3c84b0976e828c8478610eac/research/weil-moore-maximum-coclique-closest-intersection-graph.md): the missing nine stars are read off the defect rather than assumed. Compare the [A000568 Dynkin arm comparison](https://github.com/eliottcassidy2000/math/blob/ea064baccb63d82c17291b9fdbecc800deb252fa/research/weil-a000568-recursive-cyclic-triple-core.md), where a root or local arm count alone is not an enumeration, and the [K₃,₃ rank-one dictionary](https://github.com/eliottcassidy2000/math/blob/37ffa8216fa6a956c83be6c2b20a45aacb296196/research/cauchy-binary-two-side-matrix-tower-four-bit-k33.md), where rank-one sums read edge incidence. Here the Euclidean dot product reads the edge incidence of the nine-label chart exactly. No ambient existence or regularity of the comparison graph is inferred.
