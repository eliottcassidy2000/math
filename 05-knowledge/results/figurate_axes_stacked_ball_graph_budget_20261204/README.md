# A two-axis figurate space, and the graph cycle that changes its budget

## A common object for the two axes

Let S_d(n)=binom(n+d−1,d). Stack k d-simplices, each new chamber attached along one boundary facet with one new vertex. Count nonnegative barycentric integer assignments of total n−1 whose support is a face, identifying the shared face assignments. The first chamber contributes S_d(n); each further chamber contributes S_d(n−1), because its new vertex must be positive to avoid double counting. Thus
    F_(d,k)(n)=S_d(n)+(k−1)S_d(n−1).
The axis k=1 gives simplex numbers. The axis d=2 gives (k+2)-gonal numbers by taking a boundary fan of a (k+2)-gon. The axis d=1 gives 1+k(n−1). Compare the [previous separate axes and harmonic carries](../pollock_simplex_axis_20261203/README.md) and [barycentric treatment of Platonic solids](../pollock_platonic_barycentric_space_20261204/README.md).

**Positive budgets.** At d=1 the exact budget is k: the representation count must agree with the target modulo k and the least positive such count is sufficient. At d=2 the Fermat–Cauchy upper bound is k+2; the target 2(k+2)−1 forces that many because only 1,k+2 are available. See [Nathanson on the polygonal theorem](https://www.theoryofnumbers.com/melnathanson/pdfs/nath1987-55.pdf) and the published [formalization](https://isa-afp.org/entries/Polygonal_Number_Theorem.html). At k=1 the earlier divisor-aligned staircase gives exact prefix maxima d H_j and an unbounded ratio of the universal budget to dimension, so no d+2 formula. In dimension three the one-chamber row is tetrahedral Pollock, still not a complete five-term result.

**New exact interior prefix.** Write s=d+k, T_d=d(d+1)/2. The first three denominations are 1,s,(d+1)s−T_d. If s≥T_d+1, the worst minimum below the third denomination is exactly s+d−2=k+2d−2, at ds−1. Proof: only coins 1 and s are allowed, and the minimal count is quotient plus remainder. The maximum over complete quotient blocks is attained at ds−1. The final partial block has count at most d+s−T_d−1≤s+d−2. This is a global lower bound, not a claimed universal upper bound. The neighboring mixed-radix rule is fragile: the ratio of the third denomination to the second can be integral only if s divides k(k−1), by clearing the 2 and reducing (d+1)(d+2k) mod s. Thus for fixed k>1 the exact simplex carry already fails at this rung at all sufficiently large dimensions.

**Signed edit, a different operation.** Finite differencing gives
    Δ^(d−1) F_(d,k)(n) = k(n+d−2)+1.
This uses 2^(d−1) signed terms counted with multiplicity. For a target beyond k(d−1), use this expression and append at most k−1 ones to attain its exact residue; smaller targets can be paid with ones. This is a uniform signed budget, not an estimate for positive addition. It extends the earlier four-signed-row tetrahedral edit.

## For solids, the missing coefficient is a cycle rank

In a tetrahedral triangulation of a convex 3-polytope with k chambers and V vertices, all on the boundary, the earlier slice formula is
    B(n)=n+(V−2)binom(n,2)+k binom(n,3).
Compare with k stacked tetrahedra, where V=k+3. The difference is
    F_(3,k)(n)−B(n)=β binom(n,2),  β=k+3−V.
This β is the cycle rank of the graph dual to the tetrahedral chambers, with an edge for each shared interior triangular face. The dual is connected, and 4k=2 E_dual+(2V−4), so E_dual−k+1=k+3−V. For tetrahedron, cube, octahedron, icosahedron, dodecahedron the earlier triangulations give β=0,1,1,6,10. This measures precisely what is lost by just counting chambers.

At k=4, stacked tetrahedra begin 1,7,22. The integer 20 needs eight terms in that family, 7+7 and six ones. The actual octahedron has four chambers too, but one cycle in its chamber graph; its denominations begin 1,6,19, and 20 needs only two (19+1). This is an exact case in which a single new chamber-graph cycle changes the additive budget at the same target, rather than an attempt to deduce seven-term Pollock from the number of chambers.

## Unify the graph readouts without forgetting contact geometry

For any simplicial face family K, write C_K(z)=Σ_faces z^|face| including the empty face. Its barycentric series is B_K(t)=C_K(t/(1−t)); each supported coordinate contributes t+t²+... . For a graph use the clique complex. For a tournament use the complex of transitive subtournaments, which contains every arc but only the transitive triples. If T is transitive, it gives a simplex. Ordered join of tournaments gives the join of these complexes; on barycentric series this is multiplication (convolution of slice values at split heights), and on directed Hamiltonian path counts it is multiplication because the first factor must finish before the second starts. This is a common composition law, not the same operation as taking a positive sum of individual sequence values.

For a triangle-free graph G with v vertices and e edges, coning its clique complex gives
    B_(cone G)(n)=1+v(n−1)+e binom(n−1,2).
A cycle of length s gives the *centered* s-gonal numbers; the ordinary s-gonal family arises by triangulating the polygon from a boundary vertex, equivalently coning a path on s−1 vertices. In fact a connected triangle-free base produces ordinary polygonal counts exactly when it is a tree (compare v=s−1 and e=s−2). A branching tree then has the same counts as the path without the same face geometry. For a diameter-two Moore graph (v,e)=(d²+1,d(d²+1)/2); the formula applies but the result forgets the unique common-neighbor condition. The 10-vertex Petersen and pentagonal prism, both triangle-free with 15 edges, have the same coned slice series. One is nonplanar of diameter two and one is planar of diameter three. This is a hard counterexample to extracting Moore geometry from this scalar invariant alone.

The [older K5/K3,3/Petersen work](../graph_pythagorean_20261018_board.md) distinguishes two actual operations. Marking a 1+4 partition of K5 gives the Pythagorean readout (|4−1|,2√(4·1),4+1)=(3,4,5); the partition cut is K_(1,4), not K3,3. Taking the disjointness graph on the ten edges of K5 instead gives Petersen. In K3,3, the two shores are balanced and the same arithmetic readout is degenerate (0,6,6). For the literal shores p+p and p+2p compare K_(p,p) and K_(p,2p): cross products p²,2p² count edges; same-shore pairs have respectively p and p,2p common neighbors, so this is not Moore uniqueness. For fixed total a+b, the deficit of ab from the balanced AM² is (a−b)²/4; in the coned series it multiplies the quadratic coefficient binom(n−1,2). Thus AM–GM is exactly a cross-contact deficit, not a test that the contacts meet correctly.

Next useful observer: keep a face family with its marked boundary links before applying convolution, so the geometry needed for pentagon returns or tournament attachments is not discarded by the additive readout.
