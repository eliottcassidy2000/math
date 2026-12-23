# The prime frontier is a weighted hypergraph allocation polytope, integrally

Ordered session 137/223, manifest 000096-shamir-prime-field-leakage-resilient (manifest only, no cryptographic design/analysis). Independent hypergraph combinatorics extending 095's convex prime frontier and earlier Erdős151 Hall palette work.

For distinct block products R_i=p_i^a_i, set w_i=R_i-1. The characteristic derivative coordinates x_i=(p_i-1)D_i range over a polytope
x(S)>=∏_{i∈S}R_i-1, x(V)=M-1.
Expand the product:
∏_{i∈S}R_i-1=sum_{∅≠T⊂S} w(T), with w(T)=∏_{i∈T}w_i.

**Theorem.** The convex hull is literally the Minkowski sum of weighted coordinate simplices
P=sum_{∅≠T⊂V} w(T) Δ_T, Δ_T=conv{e_i:i∈T}.
Moreover EVERY integer lattice point of P is an integral allocation of exactly w(T) units at each hyperedge T to its incident vertices. Thus the subset inequalities are a complete integer feasibility test for the allocation model, not only the real convex hull.

Proof: any allocation contributes at least w(T) to S when T⊂S, giving the inequalities. Conversely construct a flow network with source→hyperedge T capacity w(T), edges T→i for i∈T capacity M (enough for every unit), and vertex i→sink capacity x_i. The total required flow is M-1. A minimal finite source-sink cut can be minimized over S consisting of source-side vertices; all hyperedges T⊂S can be left on source side, all others go sink side to avoid an M-capacity edge. Cut capacity is M-1-sum_{T⊂S}w(T)+x(S), at least M-1 exactly by the inequalities. Max-flow/min-cut gives feasibility, and integer capacities give an integral allocation. The same argument with real capacities proves the Minkowski equality.

## Canonical tournament/order points
At a block-order vertex, assign each hyperedge's entire weight to its latest member. For i, the sum of products of w over subsets whose latest member is i equals w_i∏_{j earlier}R_j, exactly the derivative x_i. This supplies a concrete ordered-hypergraph dictionary: a transitive tournament on the block labels induces coherent recipient choices for every subset. General lattice allocations need not arise from any ordering or prime word.

For 2,3,5 the singleton weights are 1,2,4; pair hyperedge weights 2,4,8; triple weight8. These partition 29 into a seven-edge weighted hypergraph. The famous binary 2ⁿ-1 cube index is recovered here for unit weights in every dimension; nonunit weights replace the cube by a product of R_i options. The 2,4,8 echo is a literal product allocation law, not a claim about twin-prime density.

Three historical roots: upper-triangle tournament metagraph tilings, prior F=U+S divisor-board prime directions, and Erdős151 Hall palette repair. This identifies exactly the missing integer degrees of freedom between discrete prime words and their convex hull. It does not establish Erdős151 or general absolute shtuka.
