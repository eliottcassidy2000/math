# Opposite Gewirtz palette banks have an exact common refinement

**Conditional on a double-Gewirtz degree-57 Moore edge.** At reshuffle rank 72 over any field, the row and column bank profiles must match: 8+11 on both axes, or 9+10 on both. Each paired bank has exactly the same named support on the relevant index set, not just the same size. This excludes crossed profiles, not rank 72 itself or Moore existence.

## No partial color can cross a bank span

Let V be the span of *complete* permutation matrices with support in one packet, over any field. Every vector in V has a constant input row sum because every generator has input row sum one. A partial permutation has each row sum either zero or one, and these two values are distinct in every characteristic. If it belongs to V and is nonzero, it hits every input slot. Its column constraint therefore makes it a complete permutation. In particular, if the total old span splits into such packet spaces with disjoint support, a new permutation in that span lies completely in a single old packet: its nonzero restriction to any packet already spends every input. This covers **four-color packets and arbitrary packet sizes**, not only the pair checkerboard of the [rank-65 characteristic supplement](https://github.com/eliottcassidy2000/math/commit/b247ee937e244278abecbc72a54d9f7bade9bc68). It also gives packet permanence directly whenever the first-split dimension equality produces the stated direct sum.

## The two-axis coupling is regular on both projections

Use the edge grid on cells (i,a), with unique neighbors in every other row and column. For a fixed row-palette bank B, write:

- R_B for ordered pairs (i,j) whose row matching belongs to B;
- S_B for the common support of the bank permutations on ordered column pairs (a,b).

A row-bank B edge is detected either by (i,j) in R_B or by (a,b) in S_B. The equivalence holds *on edges*: the actual matching of its row pair has every entry in one bank support. Analogously a column-palette bank C has coordinate relation R'_C on columns and slot support S'_C on row pairs. Both axes' supports partition their ordered off-diagonal pairs. These are not assumptions of symmetry or of a shared labeling of the permutations between the ends.

At a cell (i,a) the number of neighbors carrying bank B on the row side and bank C on the column side equals both

    |{j : (i,j) belongs to R_B ∩ S'_C}|
    |{b : (a,b) belongs to S_B ∩ R'_C}|.

For the first count, every allowed j contributes exactly one neighbor in that row; the column-bank label of that neighbor is determined by its *row-slot* support. The second count uses the transposed statement. Since the first read depends only on i and the second only on a, both are a common constant k_(B,C) across all cells. Indeed, on a fixed row i the k row matchings from these j form a partition of S_B ∩ R'_C into full disjoint permutations: at every source a their outputs are precisely the k available destinations b. Thus every joint packet is itself a palette on every row star, with fixed support. It is also a palette on each column star.

By the [eight-strip Gewirtz minimum trade](https://github.com/eliottcassidy2000/math/commit/ef38c7cd9e3515c7e579eef6b18e3e282c9f36c5), if 0<k<8 those row-star subpalettes cannot change at all. Every constituent color then occurs in every full row palette, so it is globally persistent. The same holds on the column side. Consequently a row or column **nonpersistent** bank only couples to a nonpersistent bank and every nonzero entry of that joint refinement has size at least eight. This is an integer conclusion independent of the characteristic used for the reshuffle rank.

## Rank 72: the bank pairing is forced

The rank-72 first-split classification gives 36 persistent singleton colors and two nonpersistent banks of sizes 8+11 or 9+10. It applies on both axes since the opposite reshuffle is the transpose. The 36 singleton banks pair with singleton banks. Each nonpersistent bank has size at most eleven and hence cannot split into two joint packets of size at least eight. It follows that the two banks pair uniquely by size, and for each paired pair R_B=S'_C and S_B=R'_C. This is a falsifiable equality of supports, not merely an equality of degrees. In particular the row routing graph of either paired bank commutes with the row Gewirtz adjacency: it is the sum of the column bank's automorphism matrices. Likewise on the other axis. Reversing directed edges permutes the canonical bank components, and the distinct nonpersistent sizes force each of these two banks to be inverse-stable, so their support graphs are symmetric.

This leaves the 2,900 overlap and the two *matched* profiles open. The [alternating rank-one/ordinary chart distinction](https://github.com/eliottcassidy2000/math/commit/aeda1ee58722e7bb875c594968696687903298f9) is relevant: a pairwise route count, though exact, does not recover the shared supports. The [Latin-trade common incidence](https://github.com/eliottcassidy2000/math/commit/e544e75e14437ca372005e96222f800868780745) motivates aligning the two coordinate partitions before taking their intersections. The [fixed-triple palette proof](https://github.com/eliottcassidy2000/math/commit/e214c6461d14d8858df6ac653dfcdcf3dc5d8a07) treats bank discovery by rank, whereas the constant row-sum argument here gives bank permanence irrespective of size once such a direct sum has been pinned.
