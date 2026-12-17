# The two 14-edge theta lifts have different next costs: two versus three new edges

Keep the two exact named mod-27 tables from the [four-edge theta refuel](https://github.com/eliottcassidy2000/math/blob/8aea7f0e1b71c834ae606f4925ed8ba4fa31714b/research/cyclic-thirteen-marked-theta-exact-four-edge-refuel.md), in that source's order. Keep the runner scores zero and three frieze planes at modulus 81. The first table needs **exactly two** new positions, and the second **exactly three**, with all fourteen old positions reusable. This is a comparison of descendants of the same optimal mod-9 theta, not the global minimum at modulus 81.

Branch 1, nine-digit heading as in the source (new edges at this round: [[0,11],[1,9]]):
```
(0,4):1 (1,4):1 (1,6):1 (6,12):1 (9,12):1 (2,10):2 (9,11):1 (1,11):1 (4,11):2 (0,11):1 (1,9):2
```

Branch 2, nine-digit heading as in the source (new edges at this round: [[0,1],[0,12],[1,3]]):
```
(0,4):1 (1,4):2 (1,6):2 (6,12):2 (9,12):1 (0,10):1 (2,10):2 (9,11):2 (3,7):2 (3,10):2 (9,10):2 (0,1):1 (0,12):2 (1,3):2
```

Coefficients increment upper entries by 27, and lower entries by the negative increment. Direct substitution makes the full Schur complement zero modulo 81. Their actual integer row sums are respectively
```
81·(1,2,1,0,0,0,0,0,0,0,−1,−2,−1)
81·(2,2,1,1,−1,0,0,−1,0,2,−3,−1,−2).
```
In the first support the sole isolated vertex is 3, with zero row sum. The second support is connected. In either case eliminate these row sums on a spanning tree within each nontrivial support component by adding multiples of 81, without introducing a new address or altering any bracket modulo 81. Thus the integer runner scores can be kept exactly zero.

## Exact minimality test

Use the preceding [quotient meet-in-the-middle chart](https://github.com/eliottcassidy2000/math/blob/b1e1c0d41f2431b2c104ac39ffb1dddf6d205ee3/research/cyclic-thirteen-marked-theta-exact-four-next-comparisons.md). The 34 reading coordinates are the 13 row sums and the 21 upper entries of the Schur complement in the leading-six unit chart. Here divide the row sums and complement by 27 before negating mod 3 to obtain the target. Start from the integer representatives specified by the preceding source's literal nonnegative digits. For reproducibility, the two divided Schur vectors, before negation and with pairs in lexicographic order on 6 through 12, are:
```
1,1,1,0,1,2,1,1,0,2,1,1,0,0,2,1,1,2,1,1,1
0,1,1,1,0,2,1,0,1,2,1,2,2,2,2,1,0,0,0,2,0
```
The divided row vectors before negation reduce to:
```
1,1,1,0,0,0,0,0,0,0,2,2,2
1,1,1,1,0,0,0,2,0,1,1,2,2
```
The mod-3 kernel is unchanged. Each edge column is row incidence plus its wedge restricted to that named kernel. Reduce all vectors and the two targets by their respective fourteen-edge spans, both of rank 14. Then use both nonzero multiples of each remaining column, keeping distinct physical addresses. In the first quotient no single column meets the target; matching complements among the 128 one-column sums gives the displayed two-edge solution. In the second quotient neither one column nor two distinct columns meet the target; checking two-column sums against the one-column bank gives the displayed three-edge solution. Substitute back for the unique residue choices on the old edges; all 34 equations pass on both witnesses.

The smallest mod-27 support size is tied within this pair, but its next budget already differs. The distinction resides in the marked higher residue, not in a total number of currently edited positions. As before this is about a frieze comparison table, not a forced physical Mondrian seam.
