# Rank-55 Moore grids with two Gewirtz ends have only two overlap counts

**PROVED, doubly conditional.** Suppose a putative degree-57 Moore graph has an edge whose two ends carry the named Gewirtz marks of the [two-ended overlap congruence](https://github.com/eliottcassidy2000/math/blob/28a525faa6b9e0c308430ba0273c44d11f2353b7/research/moore57-double-gewirtz-edge-overlap-congruence.md). Suppose also that stacking the row-pair matching matrices has the minimum rank 55, so it has a common palette as in the [palette rigidity theorem](https://github.com/eliottcassidy2000/math/blob/f55d2edd66e2330d431dff031505dbd1217846e1/research/moore57-edge-grid-low-reshuffle-rank-palette-rigidity_20261216.md). The number of undirected grid edges carrying both marks is then **2,900 or 3,440**. Neither value is claimed feasible. The [individual Gewirtz derangement census](https://github.com/eliottcassidy2000/math/blob/624d7074597ccb46e6021f56b8b7d49330ff2900/research/moore57-gewirtz-derangement-pencil-and-thirteen-overlaps.md) alone gave thirteen possible values without the rank hypothesis.

## Factorized palette, but with the two color labels still paired

Number the common column palette P_1,…,P_55. For each label k define Q_k(i)=j when the matching from row i to row j is P_k. Both input and output uniqueness follow from the row-star cover and transposing the reverse row-star cover. Thus Q_k is a permutation of the row labels; fixing a pair of distinct column labels (a,b) with P_k(a)=b, the corresponding column-to-column matching is Q_k itself. Both P_k and Q_k are fixed-point-free and preserve the appropriate end's Gewirtz mark by the named holonomy hypothesis. The ordered grid move for color k is exactly (i,a)↦(Q_k(i),P_k(a)). Do not sort the two displacement lists separately: it matters which two entries belong to the same color.

Write u(P_k)=8+6x_k and u(Q_k)=8+6y_k using the [census](https://github.com/eliottcassidy2000/math/blob/624d7074597ccb46e6021f56b8b7d49330ff2900/research/moore57-gewirtz-derangement-pencil-and-thirteen-overlaps.md), where each x_k,y_k lies in {0,1,2}. The palette on each side covers every ordered pair of distinct slots exactly once, so the sums of u are both 560. Hence Σx_k=Σy_k=20. The oriented overlap is
```
Σ u(P_k)u(Q_k)=5440+36 Z,       Z=Σ x_k y_k,     0≤Z≤40.
```
The upper bound follows either from x*y≤2x or from Cauchy–Schwarz and x²≤2x.

## Reversal removes the middle candidate

Reversing edges induces one involution k↦k* on the paired palette labels: P_(k*)=P_k^−1 and Q_(k*)=Q_k^−1. Since the two Gewirtz marks are undirected, both x and y are constant on each reversal orbit. Orbits of size two contribute even parity to Z. For a self-reverse color both permutations are involutions, whereas displacement 14 occurs only for orders 7 and 14. In particular x_k y_k is even at such a color too. Thus Z is even.

With B the *undirected* overlap we have B=2720+18Z. The prior congruence B≡200 mod 270 says Z≡10 mod 15. Intersecting with 0≤Z≤40 and evenness leaves only Z=10,40. At 3,440 the upper bound is saturated, so the twenty units are all supplied by ten paired colors with (x_k,y_k)=(2,2), and all remaining colors have (0,0). Thus neither end can have a displacement-14 color at that candidate. The proof needs both Gewirtz marks and the common palette. It does not constrain alternating or symmetric holonomy, and it does not identify the graph with a previously known Moore graph.
