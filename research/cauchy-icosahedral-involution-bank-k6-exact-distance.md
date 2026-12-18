# Icosahedral involution reads are edges of K6: exact fault distance

December 18, 2026. Keep the regular fiber, the sixteen-dimensional local trace kernel, and the marked endpoint-pair map of [Littlewood's icosahedral pole computation](https://github.com/eliottcassidy2000/math/blob/f49cd5aa85cc208f7cb3fab7f6ea618f56a9c17e/research/littlewood-exponential-integral-icosahedral-pole-trace-and-fiber-rank.md). Restrict the read bank to distinct order-two turns. This is an exact adversarial model for whole reports, not a numerical precision claim. If fivefold reads are allowed, one clean read already has full rank.

Let V=(standard five-letter representation of A5)^4 be the trace kernel. For g an involution, read the exact integral of exp(ξq) dA from b to gb, with b algebraic in a regular fiber and ξ nonzero algebraic. The cited transfer proof identifies the kernel of this scalar map over the algebraic numbers with V^g. Thus two states have equal reports exactly at the involutions fixing their difference. All claims below are about this physical bank of individual marked turns.

## Exact incidence dictionary

The six Sylow-five subgroups are vertices of K6. Every involution normalizes exactly two of them: each normalizer is D5 with five involutions, giving 6·5 incidences, and A5 conjugates all fifteen involutions transitively. Distinct involutions cannot normalize the same two Sylow groups: in either D5 their product generates its unique subgroup of order five. Hence the fifteen involutions are literally the fifteen unordered edges of K6.

Two distinct involutions are jointly injective iff their product has order five. Indeed their generated group is dihedral of order twice the product order, and the common fixed space in the standard five-letter module is zero iff that group is transitive. The possible orders of the product are 2,3,5; only the dihedral group of order ten contains a 5-cycle. Equivalently, the two K6 edges meet. The pair-compatibility graph is the line graph of K6.

For any nonzero state difference, at least one of the four standard-module components is a nonconstant five-coordinate tuple. Every invisibility involution preserves its equality classes, in particular a class of size one or two. The setwise stabilizer of a singleton has exactly three involutions, and so does that of a two-set. Every one of these fifteen triples of involutions is the full invisibility set of a state (give the two classes different coordinate values and subtract their mean). The triples are distinct: singleton stabilizers give the three double transpositions with that fixed point; two-set stabilizers give three with distinct fixed points, whose common nontrivial orbit of size two is exactly the named two-set. Each triple is pairwise incompatible, hence represents a perfect matching of K6, and all fifteen perfect matchings arise.

## Optimal distance and concrete banks

For a bank of distinct edges B, the minimum report distance is exactly
    |B| − max_{M perfect matching of K6} |B∩M|.
In particular the optimum for n=|B| is
    n−1   for 1≤n≤5,
    n−2   for 6≤n≤10,
    n−3   for 11≤n≤15.
For the first range take edges of a star: no perfect matching meets the bank more than once. A pairwise intersecting edge family in K6 has at most five members (it lies in a star or a triangle), so a larger bank has some disjoint pair, which extends to a perfect matching. For the middle range choose edges in the K5 omitting one vertex. A bank of eleven or more leaves at most four deletions, and every deleted edge meets only three of the fifteen perfect matchings, so at least one matching survives intact.

Therefore three involutions are necessary and sufficient to recover after one erasure, four to correct one arbitrary wrong whole report, and five to correct one wrong report plus one erasure. A single D5 supplies the star banks throughout that range. In general unique recovery is guaranteed exactly when 2e+s is strictly below the optimal distance, for e wrong reports and s erased reports. This is ordinary exact-symbol separation, allowing the erroneous value to be any complex number, not a bound on rounding errors of evaluated integrals.

The dictionary ties the [duad seam and p²qr marks](https://github.com/eliottcassidy2000/math/blob/22334daa7eddbbd35bab90bfec6ee5ab14c78fe9/research/duad-joint-seam-budget-and-p2qr-marked-split.md) to analytically marked endpoints, uses the [nine-clock joint matching chart](https://github.com/eliottcassidy2000/math/blob/22334daa7eddbbd35bab90bfec6ee5ab14c78fe9/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md) to keep perfect matchings rather than just edge frequencies, and takes the distance-versus-error convention from the [Petersen physical-read budget](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/moore-physical-cut-one-lie-exact-petersen-budget.md). The graph of incompatible pairs is KG(6,2); restricting away from one Sylow vertex gives KG(5,2), the Petersen graph. This is a literal compatibility relationship, not an assertion about the existence of a degree-57 Moore graph.

Independent exact check: enumerate the fifteen double transpositions in S5, form the fifteen invisibility triples by checking which involutions preserve each of the five singleton and ten pair sets, then count their intersections with every nonempty bank. The optimum distances for n=1,…,15 are (0,1,2,3,4,4,5,6,7,8,8,9,10,11,12), across 32,767 banks.
