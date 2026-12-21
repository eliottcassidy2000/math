# Equality graph on hypothetical maximum Moore cocliques: triangle-free, local lines and a 105 gap

Use the known [perfect-code characterization of mass-57 planes](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md) and the [49-site first-gap lemma](https://github.com/eliottcassidy2000/math/blob/f63e06f8e2ef0de0c038c98c6e30ae63c888f98f/research/moore57-343-residue-third-coclique-affine-subplane.md). Conditional on an ambient degree-57 Moore graph, form a new graph M on its maximum cocliques of size400. Make two distinct cocliques adjacent iff their intersection has size343, equivalently their indicator difference has mass57. This graph of comparison configurations has the following exact local constraints:

- M is triangle-free.
- Every nonbacktracking length-two path has endpoint intersection 295 (indicator mass105), and at most two such paths share the same endpoints.
- Each vertex has degree at most400. Equality forces a symmetric 2-(400,57,8) design of removed sets, with its dual seven-plus-one block design on 2850 exterior vertices.

## Two-step locality

Let C0,C1 be adjacent, with common core Z of size343 and plane shores P=C0\C1 and L=C1\C0. The previous lemma gives for C2 distinct from C0,C1
    z=343−7t, b=8t, p+l=57−t, t>=7,
where p,l measure the two plane shores. If C2 is adjacent to C1 then z+l=343, so l=7t and p=57−8t>=0. Therefore t<=7. Necessarily t=7, giving z=294,p=1,l=49, b=56; the endpoint intersection z+p=295. In particular no triangle exists in M.

The t=7 affine subplane is more than a count. The new equality support for C1,C2 is the projective completion of the marked affine subplane inside Z: its shores are the 49 removed sites plus the eight old plane lines through P0 on one side, and the 56 selected Steiner blocks plus the old point P0 on the other. The 49-by-56 incidence is affine; the eight line labels act as points at infinity and P0 as the line at infinity. This identifies exactly how the two different equality-chart geometries meet.

## At most two common neighbors

Suppose endpoints C0,C2 intersect in W of size295 and have disjoint differences P',Q' of size105 each. By the previous calculation any common neighbor C1 in M has 294 elements of W, 49 of each difference, and eight from outside the union. For two different common neighbors, their own intersection is 295 because they share C0, and their triple intersection with C0 is 294. Their W portions intersect in at least293, hence their P' portions intersect in at most one. If three common neighbors existed, their three 49-subsets of P' would have union of size at least 3*49-3=144, which exceeds105. Thus maximum two.

## The layer at a coclique

Fix a coclique C, and enumerate its m equality neighbors C_i. Write R_i=C\C_i and S_i=C_i\C, both of size57. For distinct i,j, the previous two-step law says
    |R_i∩R_j|=8, |S_i∩S_j|=1.
Indeed the triple intersection with C has size294, and the overall intersection 295. In the block design on C supplied by its outside graph, each R_i is an induced projective plane and each S_i is its corresponding set of plane lines as block vertices. The common S_i,S_j vertex is a line whose eight neighbors in C form their entire common R_i,R_j set: two equality planes meet in one marked line.

Counting incidence of the m sets R_i on 400 labels, Cauchy-Schwarz gives (57m)^2/400 <=57m+8m(m-1). Rearrangement yields m<=400. At m=400 every point has row degree57 by equality of Cauchy-Schwarz. The square 0–1 incidence matrix has constant row and column sums57 and row Gram 49I+8J; since it is invertible and commutes appropriately with the constant projection, its column Gram also equals 49I+8J. Hence a symmetric 2-(400,57,8) design.

Likewise incidence of the S_i on 2850 exterior vertices gives (57m)^2/2850 <=57m+m(m-1), the same m<=400, and equality forces every exterior element to belong to exactly eight S_i. Their incidence matrix transposed is a Steiner 2-(400,8,1) block design on the 400 equality neighbors (pairwise S_i intersection one). It is another marked view of the same layer, not a claim it is automatically isomorphic to the original coclique's exterior design.

No further equality-neighbor existence is assumed. M may be empty; the ambient graph itself remains hypothetical. These are necessary constraints on a second graph whose edges are the mass-57 first coincidences. They connect the 343-site residue, first-hit 49-site deletion, and actual affine-plane completion geometrically.

## Degree 400 in the equality graph is equivalent to a projective 3-space

The preceding maximal degree characterization can be strengthened at its equality case. Treat the original 400-label coclique C as points and its outside vertices as lines, with each line carrying its eight neighbors in C. This is a Steiner 2-(400,8,1) design by the Moore property. If C has all 400 equality neighbors, their removed 57-point sets are projective planes in this point-line design. Every two planes meet in a full line. Each line lies in exactly eight such planes, because each outside vertex appears in eight of the added 57-sets. The eight planes containing a fixed line have disjoint off-line parts of size49, and they cover every one of 400-8=392 off-line points. Thus every noncollinear triple determines exactly one such plane: first take the line through its first two points, then its unique plane containing the third. All intersecting lines are in a plane, Veblen's incidence axiom holds within that projective plane, and there are noncoplanar quadruples since 400>57. This is a finite projective space of dimension three and order7, with the 400 planes precisely the given equality neighbors. Conversely if the point-line design of C is a projective 3-space of order7, for every projective plane remove its 57 points and add its 57 line-vertices. They are mutually independent because every two lines in the plane intersect in C, and none meets a retained point. This produces one equality neighbor for each plane, i.e. degree400. Consequently maximum equality-graph valence is equivalent to the original coclique design being projective 3-space; the result is conditional and does not assert such a C exists.

In that equality case the 2850-vertex outside graph becomes a graph on the lines of the projective 3-space. The 49 neighbors of a line L must be skew to L, and their points cover each of the 392 points outside L exactly once (each outside point and L have a unique common neighbor in the ambient Moore graph). Thus every line must belong to one assigned spread of 50 lines, its closed neighborhood, with reciprocal membership of the assignments. If L and L' intersect, their assigned spreads are disjoint (their unique common neighbor lies in C); if skew and adjacent, the assigned spreads meet in L,L' and no other line; if skew and nonadjacent, the assigned spreads meet in exactly their unique common neighbor in the exterior graph. This is a simultaneous spread-coherence condition, not merely a count of line spreads. Every line spread automatically meets each projective plane in exactly one line: if t spread lines lie in that plane, its 57 points are partitioned as 8t+(50-t), giving t=1. Hence the earlier perfect-code test is exactly the plane view of the same spread assignment.

This yields a second explicit constructive target: an equality-graph vertex of degree400 corresponds to a compatible family of 2850 marked spreads in PG(3,7), not to ordinary local coordinate arithmetic. We establish an equivalence for the conditional maximal-valence case, not that such a compatible spread family exists.
