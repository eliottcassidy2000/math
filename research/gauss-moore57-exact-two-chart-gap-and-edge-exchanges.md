# The edge-rooted Moore grid has exactly two perfect charts, with a sharp positive defect

This develops the archived [coupled Latin edge grid](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore57_coupled_latin_matrices_20261126/README.md), [reciprocal-trade tests](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore_square_trades_20261129/README.md), and [marked erasure inverse](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore57_exact_branch_erasure_20261201/README.md). For the background edge-deletion graph see [Dalfó, A survey on the missing Moore graph](https://www.sciencedirect.com/science/article/pii/S0024379519300138). This is a constraint on any putative completion, not a resolution of the degree-57 question.

Let G be a diameter-two Moore graph of degree m+1 (m≥5). Delete the two ends of an edge and their neighbors; the m² remaining sites are an m-by-m grid. A site is labeled by its unique neighbor in each of the two removed shores. Adjacency X inside the grid joins different rows and columns, with each site having one neighbor in each other row and column, by uniqueness of the two-step route to each removed shore vertex.

## Exact defect from disjoint pairs

Write R,C for the diagonal-inclusive same-row and same-column matrices. Restricting the Moore equation to the grid gives X²+X=mI+J−R−C (the two removed shore neighbors provide exactly the two marked overlap terms). For any m-site set S, let D(S) be the number of unordered pairs in S sharing neither row nor column and e(S) the number of grid edges internal to S. The squared error in the proposed closed-neighborhood read is exactly
```
E(S) = ||(X+I)1_S − 1||² = 2(D(S)+e(S)).
```
Indeed on expanding the square the all-ones term cancels by regularity, and the sums of squared line counts encode precisely the pairs on a common line. This holds without any hypothesis on how S was selected.

A zero-error set consists of pairwise row-or-column incidents, so it must be one line. A full partition into m zero-error sets therefore consists of all rows or all columns; lines from different axes meet. In particular X alone recovers the two charts, and every automorphism of X extends uniquely to G preserving the deleted *unordered* edge: use the induced permutation of the two chart families and their blocks to add the shore vertices and the endpoints. In contrast a fully transverse set has D=binom(m,2), so its error is m(m−1)+2e(S); at m=56 every transverse Latin partition has total squared error at least 172480.

## The exact first nonzero gap, including the optimizer

For a nonlinear S let k be its largest occupancy on a line. If k≥3, each point off this line forms at least k−1 nonattacking pairs with it, so D≥(m−k)(k−1)≥m−2. Equality needs k=m−1 (for 3≤k≤m−2 the inequality is strict). If k≤2, at most m pairs share a line, hence D≥m(m−3)/2>m−2 for m≥5. At k=m−1 equality holds exactly when the outsider's cross-line meets one of the retained sites. To reach E=2m−4 also needs e=0. Every outsider has exactly one neighbor on the line; omit that neighbor. Its column/row differs from the outsider's, so its cross-line meets a retained site. These and only these swaps minimize the nonzero error.

For a partition P into m sets of size m, take the sum of squared errors. If it is not one of the two actual charts, at least two blocks are nonlinear: with just one, the other lines must all lie in one axis, and their complement is the last line. Thus E(P)≥4m−8. Equality holds precisely by swapping two adjacent grid vertices between their blocks in either actual chart. For if two blocks are the only nonlinear blocks, all the other lines have the same axis, and the remaining two lines cover the two defective blocks. Two sets each containing m−1 points on one line must have those majorities on opposite lines. The exchanged vertices must be adjacent by the one-set equality condition. Conversely that edge swap attains the bound.

At m=56, this means:
* A proposed third perfect set or partition is impossible, regardless of how it was found.
* The first positive per-block error is 108. The first positive full-chart error is 216, attained by exactly 172480 unlabeled one-edge exchanges (two axes, each with 86240 grid edges).
* A fully transverse chart misses the target much more strongly; it cannot model a third equivalent set of addresses.

The replay constructs the actual degree-seven control and checks all 1,947,792 six-subsets of its edge grid. There are 12 zero sets and 360 least-positive sets, with error 8 as predicted. The analogy with the metagraph and finite CRT reads is that a third chart with the same alphabet size need not be a valid chart; it has to preserve the marked overlaps. This does not assert that the edge grid of a degree-57 completion exists or that every possible construction requires a third chart.

Archive contrasts: [aliquot cycle/double-flip census](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/aliquot_parity_squares_20261014.json), [cyclotomic orbit remainder transport](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/absolute_ghost_cyclotomic_remainder_solver_20261210.md), and [golden packing and Smith-depth comparisons](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/absolute_golden_11_89_square_frame_trace_jets_20261209.md).
