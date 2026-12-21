# The eight-shore Moore bank cannot have a seven-sheet component

Conditional throughout on a degree-57 diameter-two Moore graph. Take eight distance-two shores at one breadth-first root. Between any two shores the adjacency is a perfect matching, so the induced bank is a 56-sheet cover of K8. Each connected component uses the same number t of vertices in each shore.

## Divisibility and trace obstruction

Any total-zero contrast of the component indicators, extended by zero, has Rayleigh quotient 7: each component is already 7-regular. On the orthogonal complement of the constant, 7 is the largest ambient eigenvalue. Thus this contrast is an actual ambient eigenvector. Every vertex in a ninth leaf shore must have its eight neighbors in the bank distributed proportionally to the component sizes. It therefore has t/7 neighbors in a component of fibre size t, so t is divisible by seven. This conclusion is automatic if there is just one component.

In fact t=7 is impossible. In a putative seven-sheet component, a vertex's one direct neighbor and six paths of length two to any other shore hit seven different vertices (by girth five). There are no vertices at distance one or two in its own shore. For the component adjacency B this gives
    B^2+B = 7I + J - diag(J_7,...,J_7).
On the shore-constant subspace B acts as K8, of trace zero. On the 48-dimensional orthogonal complement its eigenvalues solve x^2+x-7=0. They are irrational conjugates, and the restriction is rational, so each occurs 24 times. Its trace is -24, contradicting the zero trace of an adjacency matrix. Hence there are at most four components (each has t>=14), and their fibre sizes divided by seven are a partition of eight with no part one.

## Depth-six bound

Use the [weighted flow tree](https://github.com/eliottcassidy2000/math/blob/914eeb796a4554ce38313a8d0258abfde8344fd6/research/gauss-moore-weighted-tree-ties-depth-six.md) and [Euclid's eight-shore cut test](https://github.com/eliottcassidy2000/math/blob/ba9e01f49dd58a4fd6f5cae66fb4bfa89060c541/research/euclid-moore-eight-branch-peeling-depth-six.md). Keep one leaf per component in the bank, delete the other leaves and retain all nonbank vertices. Write P for the -8 projector. A vector supported on bank leaves in ker P has sum zero by its equation at the root and is constant on each bank component, by the 7-eigen equation there. It cannot be supported on the deleted leaves or on the deleted leaves plus just one retained bank leaf. A possible zero flow on an outside retained leaf is excluded by the root and its parent equations. A branch cut at center b projects modulo deleted columns to P(-7e_b-e_o); the root and any other center outside the bank give different values for (7I-A) on this proposed lift, so it is not in the deleted span either. Thus each retained cut admits nonzero flow, and P is injective on the deleted labels. The weighted direct edge ties force the full +7 kernel.

The original tree has 3249 edges. After deleting 448-c leaves it has 2801+c edges, hence at most **2805 ties** at denominator 64. If the bank is connected, one can delete its last retained leaf too (sum zero excludes a bank-supported constant), giving **2801** ties. This is not a claim about degree-57 existence or about attaining 1730 comparisons.
