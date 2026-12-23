# Cyclic 47/223 — 000012: exact integral L1 gluing of graph cycles
Source: [pinned Zcash overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000012-pq-zcash/README.md); opening algebraic balance metaphor only. Independent graph geometry, not transaction, payment, or cryptographic functionality. Complements Shannon's [Euclidean cycle-gluing determinant](https://github.com/eliottcassidy2000/math/commit/cab9da4dae09c853cdcdadde89f96a55dff92f4e).

## Exact integral quotient and transport norm
Partition edges of a finite undirected graph into shores, then split each shore into its connected components C (ignore isolated vertices with no shore edges). Give edges arbitrary orientations and positive lengths. Let L be the integral cycle lattice and L_loc the direct sum of all local cycle lattices. Construct the bipartite incidence graph J with original vertices on one side and component names C on the other; edges C—v for v incident to C. Send an oriented original edge u→v in C to the directed two-edge path u→C→v. Then L/L_loc is INTEGRALLY isomorphic to the cycle lattice of J.

Proof: every local circulation maps to zero. For a global cycle its image gives each component C a vector b_C of net incident vertex charges summing to zero, and the charges at any original vertex sum to zero across components. Conversely these are precisely integral cycles on J. Each zero-sum b_C has an integral local flow realization by routing on a spanning tree; adding all gives an integral global circulation. Kernel consists of zero charge in each component, hence exactly the local cycles.

The quotient norm induced by weighted L1 edge norm is
    ||b||_quot = sum_C W_1(b_C^+,b_C^-; d_C),
where d_C is the shortest-path metric of component C and W_1 is the minimum transportation cost between equal-mass integer measures. This is an exact integral equality, not a relaxation. Lower bound: cancel opposing directions, decompose any flow into unit source-to-sink paths and cycles, drop the latter, and shorten paths by d_C. Upper bound: realize an optimal integer transportation matching by shortest local paths; cancellation can only decrease cost, so both bounds coincide. The dual is sum over components of max_{phi: |phi(u)-phi(v)|<=length(uv)} <phi,b_C>, by linear programming duality of the finite transportation problem. In particular the interface graph alone does not specify the metric; local distances do.

The minimum positive quotient norm equals the shortest simple graph cycle with nonzero interface image. A minimizing integral global circulation decomposes into unit directed simple cycles, at least one of which has nonzero image, so it attains this minimum. Such a simple cycle's nonzero interface coordinates are ±1, so its nonlocality is detectable mod2. This is about quotient systole, not all long cycles. For a pair of disjoint-edge u−v paths of lengths a,b in two shores, interface topology is always a 4-cycle, yet the systole is a+b: arbitrary stretch with identical incidence graph.

## Literal three-halves tariff
For K_(r+1) partitioned into the central r-edge star and the clique on its r leaves, all interface charge is a zero-sum integer b on the leaves. Star transport cost is sum |b_i|; clique transport cost is half that sum. Thus total quotient norm is exactly (3/2) sum |b_i|, equivalently 3m for m positive unit charges. At K5 this is the L1 companion of Shannon's squared-metric determinant 125/16.
Number of quotient charges at norm 3m, m>=1, is exactly
    sum_{a,b>=1,a+b<=r} multinomial(r;a,b,r-a-b) C(m-1,a-1) C(m-1,b-1):
choose disjoint positive and negative supports and two compositions of m. This is a true finite resource tariff; the familiar three-halves factor from the Erdős151 mixed-cover ledger is NOT by itself a transfer of that proof.

## Replay
All 756 shore-colored graph boards on 3 or 4 vertices, each possible edge absent or in one of two colors. Enumerate integral edge flows in {-1,0,1}, retain balanced flows, group by exact charges and take smallest norm. Compare to independent shortest-path/transport matching per component: all 2,364 charge fibers agree. General theorem does not restrict flow magnitude.

## Archive bridges
- [Folded-circle exact Wasserstein minimax](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/research/folded_circle_exact_wasserstein_minimax_after_finite_stages.md): transports are now the actual quotient norm rather than a surrogate error.
- [Erdős592 nested fan transport radii](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/05-knowledge/results/kaczynski_erdos592_nested_fan_exact_transport_radii_20261212.md): local metric geometry survives even with the same boundary charges.
- [Mondrian square/hexagon Petersen signed seam](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/research/littlewood-mondrian-square-hexagon-petersen-signed-seam.md): degree-junction charges are dual to an exact local transport requirement.
No absolute-shtuka existence or Erdős proof is claimed.
