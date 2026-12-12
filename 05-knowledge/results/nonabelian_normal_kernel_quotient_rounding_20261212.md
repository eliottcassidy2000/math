# Quotient rigidity for arbitrary finite frame groups

2026-12-12 · Hadamard. Extend [Ramanujan's quaternion rounding](https://github.com/eliottcassidy2000/math/commit/1cf55e419b55a9709a61ca311c2895f2d6b2e220) to arbitrary normal kernels, weighted graphs and list-valued ports. The resulting energy bound is an exact statement about finite comparison systems, including the noncommuting Walsh frames. It requires no centrality, splitting, or commutativity.

## Rounding theorem

Let G be a finite group, N a normal subgroup of order k, and Q=G/N. Each oriented graph edge uv has a nonnegative weight w_e and a list A_e⊆G of acceptable right transports. An assignment x of frames earns w_e if x_u⁻¹x_v∈A_e. Fix quotient frames b_v∈Q. Write t_e for the number of entries in A_e projecting to b_u⁻¹b_v; an edge with t_e=0 is called bad. The frame discrepancy is d_v=b_v(x_v N)⁻¹. Partition vertices by equality of d_v. An edge is cut by the discrepancy partition exactly when its current transport projects to the wrong quotient.

Write C for the currently matched weight on cut edges. The best score with quotient prescribed by b is at least the current score plus

    (1/k) Σ_cut w_e t_e − C.

Proof: in each part D independently draw a uniform lift h_D of its discrepancy d_D, and replace x_v by h_D x_v. This fixes every quotient and preserves every internal transport, not merely its match status. On a cut edge h_D and h_E are independent. Their ratio is uniform on the appropriate coset of N; multiplying by the old endpoint frames gives the uniform distribution on the prescribed transport coset at that edge. Therefore its expected new score is exactly w_e t_e/k. Linearity of expectation is enough; cross-edge events need not be independent. The repair can be made deterministic by choosing the lift for each part to maximize the conditional expectation, with polynomially many operations in the explicit group and edge-list tables.

For a single acceptable transport at each edge, let L be the total cut weight, E its bad cut weight, and e the bad weight on the whole graph. A cut edge can be currently matched only if bad, so the possible improvement is at least (L−(k+1)E)/k. In particular:

* With a flat prescribed quotient, every maximum assignment respects it up to a single left quotient translation in each positive-weight component. An assignment cutting L units of weight is at least L/k below the maximum, with integer rounding when weights are integral.
* With a non-flat prescribed quotient every maximum assignment has L≤(k+1)e. If every nontrivial cut has weight greater than (k+1)e, *every* maximum respects the prescribed quotient exactly up to translation. On a complete board of n unit-weight vertices, if (k+1)e<n²/4 then some part has more than n/2 vertices. If its complement has size r, the stronger bound r(n−r)≤(k+1)e follows by counting just edges to the largest part.
* In the flat case, a maximum can be found by choosing representatives s_v of b_v and solving only the N-valued problem: writing x_v=y_v s_v reduces the constraint to y_u⁻¹y_v∈s_u A_e s_v⁻¹ ∩ N. This formula works even in nonsplit extensions. For a subnormal tower, the same exact reduction can be iterated at every level where the projected board is flat; each level uses its own transported labels, not the raw projections of the original labels.

## Sharp family on a simple complete board

Take any group G with a proper normal subgroup N of size k and choose a∉N. Use a clique of k+1 vertices with identity labels inside it, and one outsider. Orient outsider ports from clique to outsider; their labels are the k elements of N, once each, plus a. Prescribe quotient identity at every vertex. There is just one bad edge. All clique frames equal and outsider frame obtained by multiplying them on the right by a gives all internal matches and one external match, while cutting exactly k+1 edges against the proposed quotient. This is a global maximum: a constant clique permits at most one external match because the labels are distinct; a nonconstant clique loses at least k internal edges, so matching even all k+1 external edges only ties the constant-clique score. Thus the factor k+1 is sharp with simple edges, unit weights and a complete board, for *every* proper finite normal kernel.

If instead one uses a clique of k vertices and outsider labels precisely the elements of N, the quotient is flat, the score of the non-flat assignment loses one edge, and the discrepancy cut has weight k. This attains the flat bound exactly. Together they identify the price of discarding the fine frame: exactly one among k legal lifts on a good cross edge in the worst case, not a quantity special to the two quaternion sheets.

This also isolates what would be needed for arithmetic descent: actual integral representatives and estimates on how many good cross transports survive a lift. The finite frame result supplies a deterministic repair once those inputs exist, not their existence over the integers.
