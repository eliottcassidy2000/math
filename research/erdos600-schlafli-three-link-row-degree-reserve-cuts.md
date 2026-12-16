# Row-degree cuts after three Schläfli rectangles are placed

The [three-rectangle footprint filter](https://github.com/eliottcassidy2000/math/blob/5bd86e15b2708b90420480b957a0866379d519ac/research/ramanujan-erdos600-three-link-union-gap-and-exact-exterior-hole-flow.md) gives exact bin capacities before enforcing link degrees. A further cheap cut uses the missing degree quota *outside* any chosen row band. It can reject a joint placement even when its footprint bins and all three [exact two-link tests](https://github.com/eliottcassidy2000/math/blob/607feff98ab61e9542f08d4437f2ce682541cedf/research/erdos600-schlafli-exact-two-link-reuse-flow.md) pass.

Let R_i,C_i be the three rectangle supports; inside each rectangle the edge subgraph has every named row and column of degree 1 or 2, and its edge count is e_i. No occupied edge is shared by three. For a membership bin A_S, with S a subset of the three link names, let c_S be its required edge count, obtained from e_i, pair reuses, and the board total as in the footprint filter. For a set of rows X and subset I of link names, we must have
```
sum_S |S ∩ I| · max(0, c_S − |A_S outside X|)
  ≤ sum_(i in I) min(2|X ∩ R_i|, e_i − |R_i| + |X ∩ R_i|).
```
The left side counts forced incidences, not just occupied cells: each occupied edge in bin S is used by every link in S. The first upper bound on a link's incidences inside X is degree two there; the second leaves at least one edge for each named row outside X. There is an identical column cut. For an inexpensive labeled relaxation, try the at most 256 unions of the eight row-signature classes, the seven nonempty choices of I, and the column transpose. The capacity counts are products of signature-class sizes, so no actual labeled board need be guessed before this step. Keeping only these tests is not sufficient for an actual page construction.

A slightly stronger one-shore verifier remains finite: for a row of signature R, list the possible count vectors for edges incident in membership bins S⊆R, bounded by available columns of each signature, with every i∈R receiving one or two. A truncated product of the row polynomials tracks the required c_S over the shore. This is exact for the row conditions alone (rows select independently), but two successful shores need not select the same cells. The displayed inequality is a cheaper necessary filter.

## A named counterexample beyond footprint and pairwise exactness

Use a 3×4 board, four total edges, and the fixed supports
```
link 1: rows {1,2}, columns {1,3},   e_1=2;
link 2: row  {1},  columns {1,2},   e_2=2;
link 3: row  {1},  columns {3,4},   e_3=2.
```
The pair reuses must be (z_12,z_13,z_23)=(1,1,0). The footprint can color all four edges in row 1; there is no occupied triple intersection, and every exclusive bin has its exact edge count. Each pair even has a *named* feasible board with these same rectangle supports:
- Links 1 and 2: occupy (1,1),(1,2),(2,3),(3,4).
- Links 1 and 3: occupy (1,3),(1,4),(2,1),(3,2).
- Links 2 and 3: occupy the four cells in row 1.

No one board works for all three: link 1 needs at least one edge in row 2, while the two common edges already spend its entire two-edge budget in row 1. The cut with X={1}, I={1} therefore reads 2≤1. Link 1's rectangle footprint has enough room; its degrees do not. This is different from the omitted-column equivalence obstruction in the three-link union gap, which can fail before any degree test.

The [signed-band atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-wheel-threshold-band-component-gap.md) distinguishes an integer count from two individually optimized margins. The [minimum hole reserves](https://github.com/eliottcassidy2000/math/blob/0e1d4306de2faa1b71a9786e689ea740b9d518d1/research/erdos600-order62-size30-14-18-minimum-hole-reserve.md) keep physical row constraints; here the reserved quantity is link degree outside an arbitrary named band. The [common-wheel switch cube](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md) is another example where pair completions do not share a global assignment. This is a local filter for the fixed Schläfli host, not a new size-29 exclusion or a solution of Erdős #600.
