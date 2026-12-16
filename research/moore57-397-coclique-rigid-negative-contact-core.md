# A hypothetical 397-cell Moore coclique forces a small negative-contact core

**Conditional**, with no holonomy or automorphism assumptions. Extends the [399-extension and edge-grid 397 bound](https://github.com/eliottcassidy2000/abstract-structures/blob/9162f22e64e23bb130a66568c7f8a3c1c309b3c3/abstract-concepts/moore57-399-coclique-extension-and-edge-grid-397.md). A 397-coclique is not excluded here.

Let S be an independent 397-set in the common nonneighbor grid of an edge uv in a hypothetical degree-57 Moore graph. Outside S set x=8−|N(v)∩S|, and let B be the adjacency there. The contact equations from A²+A=56I+J are Bx=3+7x and sum x(x−1)=174. Each endpoint has x=8 and they are the only missed vertices by the preceding 397 classification. Removing the endpoints leaves budget 62. The 56 row neighbors and the 56 column neighbors each have total x=448−397=51.

## No negative outside the grid

Let A be the total negative weight in the grid and E be its excess over the number of negative cells (weight y=−x contributes y−1). On either bank R or C put P_R=sum max(x−1,0), P_C similarly, and N the sum of −x over negative bank vertices. The budget gives

    A + E + P_R + P_C + N ≤ 31.

Indeed a negative grid cell costs y(y+1)≥2y+2(y−1), and each positive excess or negative bank unit costs at least 2. For a bank vertex with x≤0, the sum of x over its grid neighbors outside S equals 3+7x−8=7x−5. Thus its grid row or column contains negative weight at least 5−7x. The nonpositive lines on each side demand at least 25 total weight: the sum of 1−x over them is 5+P for that bank. In particular A≥25 and each P≤1.

Suppose a row vertex has x<0. The opposite bank has at most 5+P_C nonpositive columns, and at least 25 negative weight lies in these columns. In the chosen row the weight inside these columns is at most 5+P_C+E, and outside at most A−25. The total is at most 11−N−P_R≤10. But the row requires at least 12. The same argument with rows and columns exchanged rules out a negative column vertex.

## Every negative grid cell has exactly nine contacts

A negative grid cell of weight y has total negative-neighbor weight M≥7y−3, and let d be its number of negative neighbors. Summing the neighbor inequality at those d vertices gives

    7M−3d ≤ dy+(A−y−M).

The right side counts the backtracks to the original cell, then bounds all other targets by the available weight. Girth at least five makes the targets distinct and disjoint from the original neighbor set. Since d≤M, this implies (5−y)M≤A−y. A single cell y≥5 already contributes excess penalty y(y−1)/2>6 beyond A≥25. The cases y=2,3,4 are impossible as well: they give M≥11,18,25 respectively, whereas the upper bound A≤31−y(y−1)/2 forces respectively 3M≤28, 2M≤25, M≤21. Hence every negative cell has weight one, i.e. exactly nine S-neighbors. Its induced negative-core degree is at least 4.

Every zero bank line contains at least five negative cells, and there are at most six such lines per bank. At least 50−A≥19 negative cells are in the rectangle of zero lines. At most one bank has a positive excess: if both did, A≥30 plus two excess units would exceed 31. If there is a bank excess at all, there are exactly 30 negative cells and the bank excess is a single x=2.

## Why 25 negative cells are impossible

If A=25, each bank has exactly five zero lines, all negative cells lie in their 5×5 rectangle, and each rectangle vertex has exactly four negative neighbors: at least four by the contact inequality and at most one per other row. The same holds from the column side. If L denotes its adjacency matrix, girth and the full grid rules bound L²+L entrywise by 4I+(J₅−I₅)⊗(J₅−I₅); both have row sum 20, so this is equality. The rectangle-constant space contributes eigenvalue 4, and the eight one-axis contrast modes have eigenvalue −1. The remaining 16 modes, with both axis sums zero, satisfy L²+L=5I. The rational quadratic is irreducible so its two conjugate eigenvalues have equal multiplicity eight. The resulting total trace 4−8−8=−12 contradicts the zero diagonal.

Thus the remaining 397 case forces **26–31 nine-contact cells**, in a subgraph of minimum degree four, with at least nineteen there on the intersection of the zero-defect rows and columns. This distinguishes a tightly constrained search from the still-open question of ruling out 397 entirely.
