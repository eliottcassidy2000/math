# Eight pruned Moore branches at depth six

Conditional on a degree-57 Moore graph, this lowers the farther-side depth-six positive-tie bound from [2857](./gauss-moore-seven-branch-depth-six.md) to **at most 2808**. If the chosen eight-branch cover is connected, the same proof gives **2801**. The unrestricted lower bound 1730 is not attained here.

## Deletion set and its rank

Use the same rooted breadth-first tree and K=15P=7I−A+J/65, with P the projection onto the −8 eigenspace. Pick eight of the 57 leaf branches. Their 448 leaves induce a 7-regular cover H of K8. Let c be its number of connected components. If c>1, retain one leaf in each component of H and delete all other leaves of H. Call the deleted set L. The induced A[L] has spectral radius less than seven, since every component of the 7-regular H has lost a vertex. If c=1, delete all 448 leaves; then K_L is still positive definite because J removes the sole constant Perron zero mode of 7I−A[L]. In both cases the deleted projection columns are independent.

The retained tree's projected edge differences span E_+=ker(A−7I). Indeed a vector in E_+ orthogonal to them is constant on the retained tree (the edge vectors are multiplied by 15 on E_+). Subtract a constant vector to make it supported on L. The resulting vector is killed by P and hence must be zero by independence of the deleted columns. The original E_+ vector is then zero.

## Three types of cut, with two constant-coordinate tests

If a cut indicator s had Ps in the span of the deleted columns, then there would be a formal f equal to s modulo a vector supported on L and with P f=0. More generally we can replace s by any vector with the same P-projection. Such f satisfies (7I−A)f=−(sum f)/65 times the constant vector.

* A retained leaf within the eight branches is present only when c>1. Restoring the leaf to L restores just its own component of H. The induced adjacency has maximum spectral radius seven, with at most one connected 7-regular component. J removes that one zero mode. Thus K on L plus the leaf is positive definite.
* A leaf v outside the eight branches has singleton cut. If f=e_v modulo L, test (7I−A)f first at any other untouched branch center. There both f and the neighbor sum are zero. At the center of v's branch the neighbor sum is 1, contradiction. No eigenvalue estimate for L plus v is needed.
* For *any* branch center b, intact or pruned, its cut projection equals −7p_b−p_o: the deleted leaves contribute zero against the test flow, and the full branch indicator is (I+A)e_b−e_o. As a formal test choose g=−7e_b−e_o. For f=g modulo L, the root coordinate of (7I−A)f is 0 because the center coefficient is seven times the root coefficient. At another untouched branch center the coordinate is 1 because the only supported neighbor is o. Again these cannot both equal the same constant. This bypasses the center Schur complement uniformly.

Take a rational f in the −8 eigenspace vanishing on L with nonzero sum on every retained cut, by avoiding the finitely many proper hyperplanes just tested. Orient the tree flow by these signs, and weight each relation by the absolute flow. Its divergence is f, hence applying A+8I kills the weighted sum. Each retained edge has integral positive mass 63 and permits the one-unit padding at denominator 64. The weighted common-displacement identity forces all relation images to vanish. Tie count is 2801 when c=1, or 2801+c otherwise.

## At most seven components

Each component of H is a cover of K8 with baseline fiber size t. At a vertex, in each of the seven other fibers there are one neighbor and six distinct second neighbors, with disjointness from girth five. Hence t≥7. At t=7, writing U for the component's fiber-incidence matrix and M for its adjacency, those seven available vertices are exhausted in each other fiber, while no distinct same-fiber vertex is at distance at most two. Therefore M²+M=7I+J−UU^T. On fiber-constant directions M is adjacency of K8 and has trace zero. On the 48-dimensional fiber-zero space its eigenvalues are (-1±sqrt(29))/2, of equal multiplicity because the restriction is rational. Its trace is then −24, contrary to trace M=0. Thus each component contains at least eight vertices per fiber, and there are at most 56/8=7 components.

Therefore at most 2808 depth-six ties suffice, with no assumption on connectivity of the selected eight branches.
