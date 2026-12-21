# Six positive depth-two ties for the far Petersen endpoint

Euler's [common-displacement construction](https://github.com/eliottcassidy2000/math/blob/2053f931a65c4de90715824129453cb34ddc83cc/research/euler-moore-cyclic-optimal-ties-shallow.md) works whenever integer relations span the affine relation space, sum to zero, and each positive and negative mass is at most H−1. The cheaper far-endpoint relations are differences of columns of B=A+2I at edges of the Petersen graph. Such differences have mass three. An edge six-cycle does not span, but a different six-edge set does.

Label vertices by the two-subsets of {0,1,2,3,4}, with disjointness adjacency. Use these six directed edges:

    01→23, 01→24, 01→34, 02→34, 03→24, 04→23.

For each arrow take the target column minus the source column of B. The arrows form a subdivided claw with center 01. Their total endpoint imbalance is g_ij=x_i+x_j with x=(-2,-1,1,1,1).

Let D be the vertex-edge incidence matrix of K5 (both endpoints positive). Then B=J+3I−DᵗD and DDᵗ=3I+J, with each J the all-ones matrix of the indicated size. On the ordinary sum-zero subspace, the kernel of B is exactly the vectors Dᵗx with Σx_i=0: applying B to such an additive vector kills it, and if Bu=0 then 3u=DᵗDu with Du of sum zero. In particular Bg=0, so the six relations sum to zero.

The six incidence differences span the six-dimensional sum-zero space on the seven vertices of the claw, since it is a tree. The three omitted pair labels are 12,13,14. For a vector in the kernel, zeroes there require x₂=x₃=x₄=−x₁, and Σx_i=0 then requires x₀=2x₁. Thus the intersection with the kernel is one-dimensional, giving rank five after applying B. This is the entire affine relation space of the far endpoint (B has five-dimensional image on the sum-zero subspace).

For an arrow u→v the adjacent vertices have no common neighbor. Their endpoints contribute one unit each on opposite sides of B(e_v−e_u), and each of their two remaining neighbors contributes another unit. Therefore both signs have three distinct support labels and mass three. Use Euler's construction with H=4: add one padding share to both alternatives, and replace that share on the subject by another label. The displacement is common and nonzero in the intended drawing. The signs' three-element supports permit three distinct Participation representatives even when the subject and the negative alternative use the same negative support. The sum of squared-distance equalities recovers all five independent relations. Hence six positive ties at depth two suffice. Six is the optimal count by the signed-lift lower bound linked in Euler's note.

The mechanism generalizes as a test, not yet as a degree-57 solution: choose a tree of cheap edge differences whose imbalance is a nonzero kernel vector, rather than requiring the directed incidence to balance vertex by vertex. The seven-vertex support can work even when a six-vertex cycle cannot. An exact split-into-triples census of distinct oriented edges found 120 six-edge sets with zero projected sum and rank five; the displayed certificate needs no census.
