# Two shore charges have independent sharp gates, even in a connected tree

[Hadamard’s forest endpoint test](https://github.com/eliottcassidy2000/math/blob/bf0da9292f02f2bfd9a73b3b0b230e92fcd846db/research/erdos600_forest_endpoint_modulus_gate_sharp_order_20261214.md) classifies a single constant charge. If different charges are prescribed on the two bipartition classes, there are **two independently adjustable modulus gates**. The minimum vertex cost is additive, with no extra vertices for connectedness.

Let F have bipartition A,B and adjacency matrix M. For a target c_A on all A and c_B on all B, define g_A and g_B as the respective gcds of the constant-one unmatched residuals on those shores, using any maximum matching (empty or all-zero gcd is zero). Then

    M y = c_A 1_A+c_B 1_B modulo m
    iff m divides c_A g_A and m divides c_B g_B.

Over the integers both products must vanish. For prescribed g,h≥2 and maximum degree Δ≥3, the minimum order with g_A=g and g_B=h is

    N_Δ(g)+N_Δ(h),
    N_Δ(z)=2z+4 ceil((z−1)/(Δ−2))−1.

A single connected tree attains equality. In particular the bound is 6(g+h)−10 for subcubic trees.

## Each unmatched equation reads only its own shore

The unimodular matched principal block and zero Schur complement are as in the source, and apply to any marked right-hand side. When solving with unmatched coordinates zero, the equation on A involves only B variables and A rows, and vice versa. Thus the cleared residual at an unmatched root on A is its original one-charge residual multiplied by c_A, and the B one is multiplied by c_B. Bézout separately on each list gives the displayed simultaneous test. Equivalently these two content invariants belong to separate free quotients of the rectangular bipartite incidence map and its transpose. It follows that the numerical gcd on each side is intrinsic, not an artifact of the chosen matching.

## Opposite matched expansions cannot share a pair

Choose one unmatched root u in A with nonzero residual D_u and one v in B with nonzero residual D_v. They exist for g,h≥2, and |D_u|≥g, |D_v|≥h. Orient all nonmatching edges A→B and all matching edges B→A. The alternating expansion from u is a forward directed search; the expansion from v is a backward-directed search. If their supports shared a matched pair (or any vertex), a directed path from u to v would exist. Its endpoints are unmatched and it alternates, contradicting maximal cardinality of the matching by flipping the path. Both expansions use distinct matched pairs internally because the graph is a forest.

Apply the [single-root pair count](https://github.com/eliottcassidy2000/math/blob/bf0da9292f02f2bfd9a73b3b0b230e92fcd846db/research/erdos600_forest_endpoint_modulus_gate_sharp_order_20261214.md) to each of these disjoint regions: the u region uses at least N_Δ(|D_u|) vertices and the v region at least N_Δ(|D_v|). As N_Δ is increasing, their sum is at least the asserted size. No estimate on overlaps for roots in the *same* shore is needed.

## Connect the two extremizers at their entry ports

Take the source's sharp tree for g with its unique unmatched root u in A, and the one for h with its root v in B (reverse the names of the shores of the second tree if necessary). In an alternating matched pair the entry vertex is the one first reached by an ordinary edge from the root direction; before connecting, it has just that parent edge and the matched edge. Pick any such entry in each tree. Their colors are opposite: B in the u tree, A in the v tree. Add one ordinary edge between them, preserving the bipartition and creating a single tree. Neither chosen entry exceeds degree three after the join.

Neither expansion changes. The u expansion can depart a pair only from its A exit, and the v expansion only from its B exit, while the bridge joins their entries. More explicitly, in the orientation above the bridge points from the v entry to the u entry, so it extends neither reachability set toward the other. Thus there is still no augmenting path between the only two unmatched vertices; the union matching remains maximum. Its two residuals are still g and h, and no other unmatched rows exist. This is the equality construction with no new vertex for the seam.

For example, two independent subcubic gates g=7,h=49 cost exactly **326 vertices** in one connected tree. Reading only a common unit charge would see gcd(7,49)=7, losing the second direction's added precision. This is an endpoint-charge theorem, not an exact-score hardness construction or an unrestricted cap-gain result.

## Archive connections

- [Rule 30 cyclotomic packets](https://github.com/eliottcassidy2000/math/blob/36d09b48e60fc79e3909de0321dda727f28d1492/04-computation/rule30_cyclotomic_hasse_packet_thm4064.py) keep the marked fibre through a precision change. Here combining the two shores prematurely keeps only their gcd, not the two marked gates.
- [Decorated square-sum two-path frame](https://github.com/eliottcassidy2000/math/blob/36d09b48e60fc79e3909de0321dda727f28d1492/05-knowledge/results/session57_square_sum_magic_paths_20261025/two-path-frame/THEOREM.md) distinguishes the two endpoint marks from an unlabeled edge sum. The joined trees analogously use specified entry ports, not an arbitrary connecting edge.
- [Zeckendorf guard automaton](https://github.com/eliottcassidy2000/math/blob/36d09b48e60fc79e3909de0321dda727f28d1492/04-computation/experiments/zeckendorf_guard_automaton_20261003.py) separates its typed representation from an auxiliary XOR charge. Here uniform and shore-marked charges are different observables on one actual graph.

## Uniform and binary marks can also be mixed

Using [Euler's binary-mark minimum](https://github.com/eliottcassidy2000/each-problem/blob/2e20d1b9d497b2bb0dee6b3ef2abf82ac20dc8af/erdos-600/forest-binary-charge-sharp-modulus-gate.md), apply the same disjointness proof for two shore-specific binary marks, or one uniform and one binary mark. For a binary shore substitute its sharp order N_bin,Δ(z)=2z+2 ceil((z−1)/(Δ−1))−1 in the sum; for a uniform shore keep N_Δ(z). To attain the bound for Δ≥3, the binary extremizer also has matched entry vertices of degree two, so the entry-to-entry bridge works and preserves all old marks. Its nonzero mark entries are on the root's shore. Thus two binary gates g,h≥2 use the sum of their sharp binary orders and exactly g+h marked vertices. That number of marks is necessary because the two root expansions are disjoint and each signed residual of magnitude at least its gcd needs that many distinct unit marks. For Δ=2 two binary extremizers attain the bound as a disconnected forest, but no connected path can have both gates nonzero: a maximum matching leaves at most one unmatched root.
