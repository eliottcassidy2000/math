# The mass-fifty Moore rectangle has an exact component ledger

Conditional on a diameter-two degree-57 Moore graph and equality in [Lagrange's mass-50 bound](https://github.com/eliottcassidy2000/math/blob/667d7b7ded178ac8c72de4b1cf31952cb0d0c0a0/research/lagrange-moore-positive-relation-mass-fifty-midpoint-obstruction.md), let P and Q be the two disjoint anticomplete Hoffman–Singleton copies. Use Lagrange's partition into P, Q, the rectangle X=P×Q of size 2,500, and the remaining R of size 650. The rectangle point (p,q) is the unique common neighbor of p and q. Write B for the 7-regular induced adjacency on R and N for the X-by-R incidence matrix.

This is the companion to [Euler's mass-57 double resolution](https://github.com/eliottcassidy2000/math/blob/2c310dd92c2a0a70b5fb08f20ed2e0d7eb30f908/research/euler-moore-equality-plane-343-resolution.md): here the rows and columns are two exact readings of permutation transversals, but the leftover register has internal edges. Its connected components, not just its size, control every linear dependence between the centered transversals.

## Transversals and all their linear dependences

Each r in R has exactly one X neighbor in each row, as the unique common neighbor of r and that row's vertex in P. Repeating for Q gives exactly one in each column. Thus the column N_r is the permutation board of a bijection P→Q. The X rows of N sum to 13 and the R columns sum to 50.

The whole Moore adjacency satisfies A²=56I−A+J. In the R block, the intermediate vertex can only be in X or R, so

    NᵀN = 56I − B − B² + J.
    (N − J_X,R/50)ᵀ(N − J_X,R/50) = (7I − B)(8I + B).

The correction in the second line is exactly J_R,R since 50²=2,500. Every centered column has both its row and column sums zero when read as a 50×50 matrix. The factor 8I+B is positive definite since B is undirected of degree 7. The kernel is therefore precisely the kernel of the usual graph Laplacian 7I−B: vectors constant independently on each connected component. Over Q or R the centered rank is 650−c with c the number of components. The uncentered rank is 651−c, since its kernel is the intersection of that same component-constant space with the total-sum-zero space. These are characteristic-zero claims.

For every component C the sum of its centered boards is zero. Hence each rectangle site belongs to exactly |C|/50 of its transversals. In particular |C|=50m_C with positive integer m_C, and the component ledger partitions 13 as Σm_C. This also follows from the fixed-fiber count, but the Gram identity proves the converse: there are no other dependencies. Individually, two distinct transversals coincide in one site exactly when their vertices in R are neither adjacent nor at distance two inside R; otherwise they coincide nowhere.

## Two strong equality tests

A component with m_C=1 is a Hoffman–Singleton graph: its 7-regular radius-two ball has 1+7+7·6=50 vertices by girth at least five. Conversely, a third induced Hoffman–Singleton copy anticomplete to P and Q is contained in R, and its seven internal neighbors exhaust the induced R degree, making it a size-50 component. Thus the number of additional copies anticomplete to both is exactly the number of 1s in the ledger.

If the ledger is thirteen 1s, label each X cell by its row, column, and its unique adjacent vertex in each of the 13 new copies. Any pair of these coordinates takes every ordered pair exactly once. For row and column this is the rectangle labeling; for a row or column together with a new copy it is the transversal property; for two different new copies it is the one-site overlap rule for different components. So this most split case requires 13 mutually orthogonal Latin squares of order 50, equivalently 2,500 rows of an orthogonal array of strength two with 15 coordinates of size 50. Neither the existence of a smaller ledger nor the exclusion of the most split ledger follows from this note; the array condition alone is not a Moore-graph construction.

## A local resolution after deleting two radii

Here is an extra constraint beyond the independent [Latin-square condition](https://github.com/eliottcassidy2000/math/blob/0fdb05857b611fb5c00d0e3bf0ac176578801378/research/lagrange-moore-far-equality-rectangle-latin-resolutions.md) and [spectral transfer](https://github.com/eliottcassidy2000/math/blob/945e9d6d09836f185cbdf8655a1c85e263ea492f/research/littlewood-moore-rectangle-two-covers-spectral-transfer.md). For one component C of size 50m, write S_x for its m neighbors at rectangle cell x. Then:

1. Each S_x is a distance-three packing (distinct members are at least three apart in C). The 50 banks in each row or in each column partition C. Any pair at distance at least three in C appears in exactly one cell, and no closer pair appears.
2. At any cell x, remove the closed radius-one neighborhoods in C of its m members. These stars are disjoint, so 8m vertices are removed. The remaining 42m vertices are partitioned, exactly, by the 42 banks S_y at the actual X-neighbors y of x.

For the second statement, a vertex r in the complement is neither adjacent to x nor joined to x in two steps via C. The unique common neighbor of r and x must therefore be in X (r has no edge to P or Q). Conversely a vertex in a bank of an X-neighbor cannot be in the removed stars: that would give a triangle, or two common neighbors. This gives the partition. In particular the 42 marked rectangle neighbors must form a common exact cover in every component independently; passing a row-cover or column-cover test is not enough.

For m=2 the banks are exactly the edges of the complement of the square of the 100-vertex component. This is a simple 50-regular graph: the radius-two ball has 50 vertices, including its center. The rows and columns supply two orthogonal 1-factorizations (every edge once, and a row-factor and column-factor meet in one edge). Moreover each cell edge has a prescribed disjoint matching on the 84 vertices left after deleting its endpoints' two closed neighborhoods in the original 7-regular graph. The 42 slots of this matching must be the same rectangle positions for *all* components. This gives an exact-cover compatibility test even if the ledger has no size-50 component, without implicitly assuming the banks are singleton Latin symbols.
