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
