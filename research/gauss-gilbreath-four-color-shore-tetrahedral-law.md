# Four colors on one shore: the sharp cubic torsion constant is tetrahedral

For the [linear three-shore inventory read](https://github.com/eliottcassidy2000/math/blob/13850037acd10cebb2650523ff116d6d2eba5768/research/fermat-gilbreath-linear-three-shore-torsion.md), with four colors on the thin shore and m total colors, the largest finite torsion order is
```
m³/108 + O(m²).
```
The extremal leading coefficient comes from a subdivided planar K4 with four named face labels. The proof extends the [three-label theta bound](https://github.com/eliottcassidy2000/math/blob/b6e93fea5e9a84bd19d18d8b0ef8abc4592ef077/research/gauss-gilbreath-linear-three-color-shore-theta-law.md): with four labels, three independent cycle sums benefit from sharing six routes, rather than using a bundle of four parallel routes.

## Cotrees bound the circulation determinant

Normalize the four labels to 0,e1,e2,e3 in Z³ and eliminate forest edges by units. If the circulation lattice has rank below three, select independent fundamental cycles and a nonzero coordinate minor. Each cycle vector has coordinates of size O(m), so the order of the torsion, a gcd of maximal minors, is O(m²). At full rank choose three independent fundamental cycles. Their union has cycle rank exactly three: all edges other than the three selected chords belong to the original forest, and the three cycles are independent in that union. Remove bridges and compress degree-two chains. A component that is just a cycle becomes a single loop. There are at most six compressed routes (the degree sum gives at most 3r−3 on each connected component of rank r≥2). Their total original length is at most m+3; the precise additive constant is immaterial.

Write B for an integer cycle-basis matrix on this core, with rows forming a lattice basis of rank three. The selected fundamental cycles are such a basis, since their three chords form the nonforest edges; suppression preserves the basis up to unimodular change. Let P have one row for each route's signed label sum. The desired matrix is BP. With w_e=ceil(length_e/2), each route sum is in w_e times the convex hull of the roots e_i−e_j, using e_0=0: pair the alternating signs, and retain a possible extra signed label. Every determinant of three root vectors is 0 or ±1, by the oriented incidence matrix of the four labels (or a forest unit elimination). By multilinearity, every three-route minor of P is bounded by the product of the respective w_e.

A nonzero three-column minor of B has magnitude one and corresponds to deleting a cotree, i.e. leaving a spanning forest. Indeed restriction of integer circulations to the removed columns is an integral isomorphism when the complementary edges are a forest; otherwise a cycle supported there lies in the kernel. Cauchy–Binet therefore bounds |det(BP)| by the weighted cotree polynomial Q of the rank-three core, with total weight S=Σw_e≤m/2+O(1).

## The sharp weighted core bound

A rank-one component gives its total cycle weight. A rank-two component gives at most S²/3 by the theta bound ab+ac+bc, or at most S²/4 for split cycles. Bridges factor the cotree polynomial over the parts. Consequently every decomposition into smaller ranks gives at most 4S³/81: for the 1+2 split maximize S1·S2²/3 at S1=S/3; three independent cycles give S³/27.

For a connected nonsplit rank-three core, expand each vertex of degree greater than three into a trivalent tree, assigning zero weights to the inserted edges. This does not change Q, since a nonzero monomial never removes an inserted edge and contracting those retained edges recovers the original forest. The resulting connected cubic multigraph has four vertices. If it has a loop, its remaining incident edge is a bridge and the preceding bound applies. If it has no bridges or loops, it is either K4 or a square with two opposite sides doubled: a double edge consumes two ports at each endpoint, so their remaining edges must go to distinct other vertices, whose remaining ports make the other doubled side. Three parallel edges would disconnect the graph.

For the doubled square, let P0 and P1 be the sums of the weights of the two doubled sides, and W the sum of the two single sides. With individual doubled weights p,q and r,s, its cotree polynomial by direct expansion is
```
P0 P1 W + P1 pq + P0 rs
≤ P0 P1 (W+(P0+P1)/4) ≤ 16S³/243.
```
For the last inequality put x=P0+P1 and maximize x²(S−3x/4)/4 over 0≤x≤S. This is strictly below 2S³/27. On K4, Q=det(B diag(w) Bᵀ); log Q is concave where positive, by the log-determinant Hessian along any affine matrix path. Permuting the four vertices preserves Q and averages all six weights to S/6, which therefore maximizes Q. There are 16 spanning trees (four stars and twelve paths), giving Q≤16(S/6)³=2S³/27. This proves the upper bound m³/108+O(m²).

## Planar face construction attains the coefficient

Take a planar tetrahedron graph K4. Replace each edge by an even route of length 2h; the expanded graph is bipartite and simple. Its four faces are the four thin-shore colors. Orient each core edge temporarily and alternate its left and right face labels from its starting endpoint. Because length is even, viewed from the other endpoint the first label is instead the left face in the reversed direction. At a trivalent vertex the three outgoing left-face labels are distinct, so incident edges never repeat a label. Thus all two-coordinate projections of the tensor are injective.

Use the three oriented bounded-face cycles as the basis B (they generate the cycle lattice by the planar dual, or by eliminating three independent edges separating faces from the outside). On each route the label difference is exactly h times its signed bounded-face incidence column, with the outside label zero. Choosing the common orientation convention gives the matrix h B Bᵀ (a global minus sign has no effect). This is the reduced Laplacian of the dual K4 multiplied by h; its Smith factors are h,4h,4h, and determinant 16h³. The total palette is 12h+2, including four face labels. Padding with unused colors does not affect torsion. Thus the tetrahedral face geometry realizes the sharp leading scale.

This is a finite three-shore inventory theorem; the realizability of its masks by actual consecutive primes remains separate.
