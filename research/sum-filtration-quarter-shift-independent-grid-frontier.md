# Independent grid: exact two-seam frontier for thresholds 3/4 and 5/4

This answers [Shannon's fixed-grid question](https://github.com/eliottcassidy2000/abstract-structures/blob/50469c436877b0d4e2a11b356ebf19b15f4625dd/research/shannon-sum-filtration-seams-with-fixed-grid.md) for its original fixed thresholds. It is different from the [grid-dependent half-bin family](https://github.com/eliottcassidy2000/abstract-structures/blob/a38252ea46af9daf23fe9625f79f0e8a1a90c06e/research/shannon-sum-filtration-three-bin-frontier.md), where the shift changes with k.

Take uniform marginals on [0,1] with mass exactly 1/k² in each cell of the independent uniform k×k grid. Let x,y be the masses of the two sum atoms. The feasible region is closed under shrinking coordinates (replace the removed seam submeasure by the residual cell couplings), and the following are its exact maximal vertices, up to swapping x,y:

| k | Maximal vertices / envelope |
|---:|---|
| 1 | (3/4,0), (1/2,1/2), (0,3/4) |
| 2 | (3/4,0), (0,3/4) |
| 3 | (17,9), (16,12), (12,16), (9,17), all divided by 36 |
| k≥4 | Rectangle [0,U]², where U=(3k/4)/k² if 4 divides k, and U=(2 floor(3k/4)+1)/k² otherwise |

In particular k=3 has sum cap **7/9**, larger than k=2's 3/4, but it is no rectangle: the one-seam maximum 17/36 leaves only 1/4 for the other seam.

## A uniform construction for k≥4

Reflect the second coordinate so the seams are translations ±1/4. Refine each grid bin to four equal pieces. The + seam shifts indices by k and the − seam by −k in the refined grid. Depending on k modulo 4, select the following *source phases* (indices mod 4):
```
k mod 4     + seam     − seam
0           {0}        {1}
1           {1,3}      {0,2}
2           {0,2}      {1,3}
3           {0,2}      {1,3}
```
For each seam each old cell that it meets in positive length contains exactly one selected refined segment: for residue 0 there is one four-piece overlap; for residue 2 each overlap has two consecutive phases; for residues 1 and 3 there is a one-piece overlap and a three-piece overlap, and the chosen phases hit one each. The table also gives disjoint *target* phases after advancing by the corresponding shift. Thus no refined row or column has competing selected edges, and 1/(4k)≥1/k² so all usable original cells can take their full quota. The remaining marginal measures are filled by Shannon's residual product rule without adding either seam. Counting intersections with the row and translated column boundaries over length 3/4 gives the stated U: the two boundary sets coincide when 4 divides k, and otherwise contribute floor(3k/4) distinct interior cuts each.

## The three small grids

At k=1 the four quarter positions form a directed path. With a_i the mass on i→i+1 and b_i on i+1→i in units of 1/4, summing row and column capacities gives x+y≤1 and 2x+y≤3/2 (and its reflection). For the latter use the six capacity rows containing a0, a1+b0, a2+b1, a0+b1, a1+b2, a2; the sum covers every required coefficient. The two extreme directions are the three parallel forward or reverse edges. Two disjoint swaps of adjacent quarter cells give x=y=1/2. The k=2 result is Shannon's original triangle.

For k=3 use 12 fine positions, an edge i→j whenever j−i=±3, a capacity of 3 at each fine row and fine column, and 4 at each original cell, in units of 1/36. Write X=36x,Y=36y. The one-seam formula gives X,Y≤17. The other upper inequalities are X+Y≤28 and 3X+Y≤60 plus its reflection. Here are short integer dual covers; R,C denote fine rows and columns and G denotes original cell. Every + edge is covered at least by its X coefficient, and every − edge by its Y coefficient.
```
X+Y:  R4 R5 R6 R7 G00 G01 G21 G22
3X+Y: R0 C2 C3 R4 C6 C7 2R8 G00 3G01 G11 3G12 G22
```
The two maximal vertices not supplied by reflection have these attaining integer loads (i→j:amount):
```
(17,9): 0→3:3 1→4:1 4→7:3 7→4:1 7→10:2 8→11:3
        11→8:1 3→0:1 2→5:3 5→2:3 6→9:2 9→6:3
(16,12): 0→3:3 1→4:1 4→1:1 10→7:1 4→7:2 7→4:2 7→10:1
         8→11:3 11→8:1 3→0:1 2→5:3 5→2:3 6→9:3 9→6:3
```
Every listed load satisfies the fine and coarse caps; unlisted loads are zero. Reflect and mix, then fill residuals away from the seams. The dual covers and loads prove the exact polygon without numerical optimization.

The phase selection describes an exact local lift, not global descent. It links the [marked six-point cuts](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md), [named direction reuse in the plane compiler](./plane-flag-gilbreath-compiler-and-conflict-graph.md), and the atlas's [coherence versus integral cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The simultaneous identities here concern seam measures, rather than the actual filtration in a number-theoretic comparison.
