# Unit-edge subtour gluing preserves the entire marked integral face

2026-12-11. Euler's local prism/seam construction glues two fractional subtour vertices and takes the lcm of their denominators. The same operation is an **integral affine product of faces**, not only a vertex test. In particular it gives an exact gluing law for counts of all fixed-budget noisy banks on the seam face, even when the factors have free parameters rather than a unique vertex.

Take two allowed support graphs meeting only in their reference vertex o, with other vertices A and B. Prescribe a distinguished reference edge ou on the A side and ov on the B side. On each block use the degree-two subtour polytope: nonnegative edge weights, every vertex of degree 2 and each nontrivial cut of weight at least 2. Mark the face where the distinguished edge has weight 1. To glue, drop ou and ov, add uv of weight 1, and keep every other edge. Then

    (A-face) × (B-face)  ≅  (glued face uv=1)

integrally and affinely. The maps only drop and restore coordinates fixed at 1. For pair-read locality, reverse one block if necessary and place u and v adjacent, as in Euler's construction. This is a result for the supported subtour model; it does not assert that every optimal bank belongs to this face.

## Proof with both directions and exact cut cost

After gluing, each nonreference degree stays the same and the reference degree is 4−2=2. To check a cut choose its side not containing o and let S_A,S_B be its restrictions. If both are nonempty, the two original block cuts contribute at least four in total. The only change is a loss of two when both u and v lie in the cut side, and zero otherwise. If just one side is nonempty, any removed reference edge is exactly replaced by the seam crossing. Thus the glued point is feasible.

Conversely, take any supported feasible point on the glued face with uv=1. In the glued graph the weights of the cuts around all of A and all of B sum to the reference degree 2 plus twice the seam weight 2. Each cut has weight at least two, so both equal two. Remove the seam and restore the two distinguished reference weights to 1. The degrees at u and v stay two, and the two whole-block cut equalities make the reconstructed reference degree two on each side. For any cut in a reconstructed block, take its side away from the block reference: its weight is exactly the weight of that same side in the glued graph, since the seam replacement contributes equally. All restored cuts are therefore feasible. This is inverse to the stated integral map.

## Integral consequences

At dilation t for any nonnegative integer t, the exact number of integer weights on the glued face is the product of the two integer counts on the input faces (their distinguished edge now has weight t). Equivalently the Ehrhart quasi-polynomial factors pointwise. The same t is mandatory on both sides, so integer decompositions are paired at the common scale rather than chosen separately. Dimensions add, faces restrict accordingly, and vertices are precisely pairs of input vertices. For rational vertices the least positive integral dilation is the lcm of the two input denominators, because deleting their fixed unit coordinates neither hides nor creates a denominator. Thus any new obstruction from this seam is fully accounted for by synchronized integral scales, not by loss of an unmarked parameter.
