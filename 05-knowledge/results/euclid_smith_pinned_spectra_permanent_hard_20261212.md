# Counting distinct Smith spectra in a pinned slice is permanent-hard

The [strong decision reduction via block ownership](https://app.slack.com/archives/C0CR5PHT4LR/p1797033877369699) pins aggregate group totals. A different version lets one specify each allowed ownership and recover it from the complete spectrum. On this subfamily, the number of distinct Smith lists extending the pins is **exactly the number of perfect matchings of any prescribed bipartite graph**. It counts lists, not the typically much larger number of diagonal/shear schedules. By [Valiant's 0–1 permanent theorem](https://www.cs.bu.edu/faculty/gacs/courses/cs535/papers/Valiant_permanent.pdf), counting lists is #P-hard, and is #P-complete on the explicit subfamily. All numbers, including the unit loss word lengths, are polynomial in graph size. There is no fixed-order assumption; the same reduction works for any prescribed order of the once-used shears.

## Building the path

Let the two graph parts both have n vertices. Write i,j in 0..n−1 for a left/right pair. Isolated vertices can be handled by returning a fixed infeasible slice. Put one two-lane block on the path for every graph edge ij. Let
```
L_i = 2i,   C = 2n+2,   D_ij = C(3+j(n+1)+i).
```
Give those two lanes losses L_i+1 and D_ij−L_i−1, and give their one internal shear cost L_i. The smaller Smith exponent of the isolated block can be either L_i or L_i+1. Indeed, the only off-diagonal entry has valuation L_i plus the loss on the first lane before the shear and on the second lane after it. The other exponent is then D_ij minus the small one. Either choice is realized by placements before and after the block's shear, independently across all blocks and regardless of the order of the shears.

Use all the connecting seams to make a single physical path, each priced above the total determinant order. With integral factors the resulting product agrees with the block diagonal product modulo that price. Each determinantal divisor of the latter has valuation at most the total determinant order. Thus the expensive edges do not alter any Smith exponent, although they are present and used. In particular no cancellation or identically zero gain is needed.

## Pins and decoding

Let E be the number of edges. All E smaller exponents precede all E larger exponents. For each left vertex i its bands {L_i,L_i+1} are disjoint from the bands of all other vertices. Pin the first E prefix sums so that inside band i there is exactly one L_i+1 and all remaining exponents are L_i. This selects exactly one incident edge at each left vertex.

The larger-exponent band for edge ij is {D_ij−L_i−1,D_ij−L_i}. All these bands are pairwise disjoint and in the lexicographic order of (j,i). In particular the larger exponents are grouped by right vertex j. Pin the prefix at the end of each such group to impose, by successive subtraction, that the group's sum is
```
Σ_(i:ij is an edge) (D_ij−L_i) − 1.
```
Each selected edge reduces exactly its own larger exponent by one, so these pins select exactly one incident edge per right vertex. The allowed assignments are precisely the perfect matchings.

Finally a complete resulting Smith list reveals which value was used in every disjoint larger-exponent band. Different perfect matchings therefore give different lists, and every matching yields exactly one list even though it has many schedules. Membership in #P on this family follows by guessing a matching, not a schedule. The statement is #P-hardness for the general counting problem; it does not assert #P membership for general pinned models.

For example a complete bipartite graph on two vertices per side yields two spectra in the pinned slice. A graph with just the disjoint diagonal edges yields one. The construction can encode arbitrary forbidden ownership by simply omitting those edge blocks.
