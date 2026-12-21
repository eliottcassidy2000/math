# Five thin-shore labels: the exact planar constant and the K3,3 fork

The [tetrahedral law](https://github.com/eliottcassidy2000/math/blob/3a61b82f51ebd8392ea85afdb41d824e59adc56e/research/hadamard-gilbreath-four-label-shore-tetrahedral-torsion.md) extends up to the first genuine nonplanar fork. For five labels and m total colors the sharp **planar-core** torsion leading constant is **3/4096** times m⁴. The unrestricted leading constant is between **3/4096** and **1/1296**, and only a subdivided K3,3 core can improve the planar construction. This narrows the finite mask question to one core; it is not a prime-realization statement.

Use the same spanning-forest reduction and select independent cycle relations. At rank below four all minors are O(m³), so assume rank four. The four selected cycles give a graph core of rank four. Suppress degree-two paths, using a weight ceil(length/2) for each oriented route as in the tetrahedral proof. Denote the total weight by S≤m/2+O(1). A route vector is in the corresponding dilation of the A4 root polytope. Its exterior minors on unit roots have magnitude at most one.

## Planar: triangular bipyramid in the dual

In the planar case take the four bounded face cycles as an integral basis, and reduce the dual incidence matrix. The determinant is at most the weighted spanning-tree polynomial of the dual on five vertices. Parallel edges can be summed, loops discarded. Since the dual is planar, some edge is missing; enlarge the palette of dual edges to K5 minus that edge, assigning zero weights when needed. The maximal polynomial for fixed S is obtained with symmetric weights by concavity of log determinant for the reduced weighted Laplacian, averaging over the symmetry group of K5 minus an edge. (The polynomial is independent of the grounded vertex; singular choices contribute zero.) Write a for each of the three equatorial edges, and b for each of the six pole-to-equator edges.

The nonzero Laplacian eigenvalues are 3b, 5b and 3a+2b twice. The tree polynomial is
```
3 b²(3a+2b)² = 3 b²(S−4b)²  ≤  3 S⁴/256,
```
with equality at b=S/8, a=S/12. After S=m/2+O(1) this gives 3m⁴/4096+O(m³).

Attain it integrally: use a triangular prism, the embedded dual of the triangular bipyramid, with its five faces as the labels. Replace its nine edges by even paths, alternating the two faces meeting at the original edge, as for K4. Assign each route half-length 2h if the corresponding dual edge is equatorial, and 3h otherwise. There are 6 original vertices, S=24h, so the total palette is m=6+2S−9+5=48h+2. The relation matrix is the reduced weighted bipyramid Laplacian, exactly, and its determinant is 3888h⁴. The cyclic face order gives distinct incident labels at each prism vertex, guaranteeing the three coordinate-pair projections are injective. Padding with unused colors gives the claimed leading constant for all large palettes.

## Nonplanar: only the K3,3 core remains

Any nonplanar graph contains a Kuratowski subdivision. K5 is impossible at rank four, because it has cycle rank six; a subdivision of K3,3 already uses the full budget. Thus no additional nonbridge cycle edges occur, and after suppressing degree-two routes the active nonplanar core is K3,3. For any full integral circulation matrix C on this core, the absolute value of a four-column minor is 1 exactly on the complements of spanning trees and zero otherwise. This follows by solving the tree edge flows integrally from the chord flows; any remaining forest failure produces a cycle supported on the complementary edge set. Cauchy–Binet with the A4 route vectors bounds the determinant by the corresponding weighted cotree polynomial. The polynomial equals det(C diag(a_e) C^T), so log-concavity allows averaging over the edge-transitive core. At equal edge weights it is 81(S/9)^4=S⁴/81, giving m⁴/1296+O(m³). Here 81 is the spanning-tree count of K3,3 (Laplacian eigenvalues 3 with multiplicity four and 6 once).

For four labels the analogous relaxation is tight because the route vectors can be read as dual edge differences. K3,3 has no such planar dual, so the remaining task is to exploit that difference: which weighted cotree minors can simultaneously be witnessed by four independent differences among *five fixed labels*? The relaxed bound is just 256/243 times the sharp planar leading coefficient.
