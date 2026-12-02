# Spectral shared labels, tournament holonomy, and what an ordinary triangle forgets

2026-12-02. Exact local constructions and obstructions. This follows the [pointing derivative](../tournament_pointing_derivative_20261202/README.md): explicitly choosing what the local views can see changes the global statistic. It also gives a toy model for [physical matching and incompatible Moore projections](../moore57_quadratic_tensors_20261125/HADWIGER-NELSON-PHYSICAL-SLOTS.md), not a Moore construction or a Hamiltonian-count result.

## Which costs are actually being compared?

[OpenAI's Euclidean tensor geometry preprint, Theorems 1.1 and 5.3 and Proposition 5.2](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf) identifies the spectral price of one common bit on a Euclidean flat with normalized mean width. It is half the convex-hull perimeter in the plane, and hence 3/2 for the unit equilateral triangle. The proposition concerns an *already present equal basis label*, not mere equality of marginals. The interior copy is free in spectral price, not a claim of a zero-wire physical protocol. A multi-marginal transport cost has to be specified; the geometric Steiner minimum is a comparison with building a connected tree, not a universal lower bound in optimal transport.

There is a precise same-model comparison. Suppose a tree tensor network with wires of dimensions d_e produces the q-valued diagonal at marked terminals. Any edge e separating two nonempty terminal sets is a cut of rank at most d_e, whereas the diagonal has rank q across that cut. Thus d_e≥q on the minimal spanning subtree of the terminals. The sum of length(e) log₂(d_e) over the network is at least (Steiner length) log₂(q). On a Steiner tree with dimensions q, equality tensors at the vertices realize the diagonal at that cost. This is an actual tree-network obstruction even if the internal operations are arbitrary linear maps. Cycles can beat it asymptotically. The arithmetic filter needs no signed cancellation: simultaneous local masks and contraction suffice. With independent uniformly chosen wire inputs, the surviving labels in the triangle construction are a q^{-1-o(1)} fraction for the near-quadratic construction, so it is not a deterministic classical protocol.

## An exact tournament realization, and its wrong-way shadow

Make three labelled panels A,B,C with q vertices each (these are value slots, not the three tensor parties). Choose any orientations within panels. A pair accepted by its local mask is oriented A→B, B→C, or C→A, according to its panel pair. A rejected pair is reversed. The *specified-direction* transversal triangles are precisely the simultaneous survivors. In the user's arithmetic construction, with indices i,j,k in successive panels and S progression-free, accepted masks are j−i∈S, k−j∈S, k−i∈2S. Survivors are (i,i+d,i+2d) with d∈S. Any two coordinates determine the label, so the masks give an exact diagonal after local relabelling of the pair views.

The marked direction is essential. Write A(u,v), B(v,w), C(w,u) for the Boolean forward masks, F=∑ABC and R=∑(1−A)(1−B)(1−C). The unmarked number of cyclic transversal triples is F+R, and
\[
F+R=q^3-q(E_A+E_B+E_C)+\sum_{u,v,w}(AB+BC+CA).
\]
The cubic term cancels exactly. Here E_A,E_B,E_C are forward edge totals; the wedge terms use just the two degrees at each common vertex. Consequently separate degree summaries may agree, and even the ordinary cyclic-triangle count may agree, while synchronization changes. For q=12 and S={1,2,4}, a direct replay finds 22 forward labels and 940 reverse cyclic triples.

There is a stronger qualitative limitation on *any* three coordinate masks with unique local readouts. Trim each mask to the edges occurring in accepted triples. The associated undirected tripartite graph consists of edge-disjoint triangles with **no extra triangles**: each pair is in at most one triple, and trimming cannot add triples. If there are M labels then at least M edges must be removed to destroy all triangles, while M≤q²=o(q³). The [triangle removal lemma](https://arxiv.org/abs/1006.1300) implies M=o(q²). Moreover R≥q³−3qM by excluding every triple using a forward edge, so after trimming almost all transversal triples have the wrong cyclic direction. An exponent of two is possible asymptotically via Behrend; a positive fraction of q² is impossible for this mask model. This is not a bound on all general linear restrictions.

Even general linear restrictions cannot reach the exact full diagonal of size q² from a q-by-q-by-q triangle when q≥2. If they did, all three local maps would be invertible by their dimensions and the target flattening ranks. But any nonzero slice of the triangle tensor along one party is, up to permutations, q copies of the same coefficient matrix, so its rank is at least q. The diagonal has a nonzero rank-one slice. This minimum slice rank is preserved by invertible local maps.

## A three-panel permutation theorem

Let the accepted edges at each interface be a perfect matching, with maps σ_AB, σ_BC and σ_CA. A local observer always sees exactly one outgoing accepted pair and exactly one incoming accepted pair. But the number of shared labels is
\[
F=\#\operatorname{Fix}(\sigma_{CA}\sigma_{BC}\sigma_{AB}).
\]
The product is the return permutation around the panels. All integer counts from 0 through q occur except q−1: fix the desired labels and cycle the rest; a permutation cannot move just one label. Set the panel interiors transitive and keep their orders fixed. At every vertex the two other panels contribute a total of q out-neighbors, independently of the matchings. Thus the entire tournament has one fixed score sequence and therefore one fixed ordinary directed-triangle count, even though its marked synchronization ranges from 0 to q. Specifically the total cyclic transversal count is q³−3q²+3q; F and R trade against one another. The missing q−1 here is a permutation constraint, not one of the Chan–Pak gaps.

This suggests what to retain in a tournament observer: a return map, or at least its fixed points, rather than the number of ports or the raw number of cycles. It offers an exact miniature of why filling every Latin row separately does not certify joint closure in a Moore chart. Generalizing the loop test to several overlapping relabellings means checking the actual products, not just their one-step margins.

## Beyond the triangle: one local filter for every polygon length

Fix r≥3 panels and q slots in each. Choose S ⊂ [1,floor(q/(2(r−1)))] so that the average of r−1 elements of S belongs to S only in the all-equal case (repetitions allowed). On interfaces 1–2 through (r−1)–r accept x_(j+1)−x_j∈S, and on the closing interface accept x_r−x_1∈(r−1)S. A specified-direction cycle in panel order gives an average equation, so the entire accepted sequence is x_j=a+(j−1)d with d∈S. Any adjacent pair, including the closing pair, recovers a,d. The number of accepted labels is exactly ∑_(d∈S) (q−(r−1)d). This selects specified-order transversal cycles only; it is not a claim about all cycles in the tournament.

For completeness, a fixed-r Behrend sphere argument supplies |S|=q^(1−o(1)). Encode d-dimensional vectors with digits 0,…,m−1 in base b=(r−1)m and group by their squared Euclidean norms, at most 1+d(m−1)² possibilities. One norm shell has at least m^d/[1+d(m−1)²] vectors. An average equation among r−1 encoded values and another on the shell has no carries, so it is the same vector equation. Strict convexity of squared Euclidean norm forces all equal. Take d of order sqrt(log q), m of order (q/[2(r−1)])^(1/d)/(r−1), and shift by 1 to avoid zero. Adjust m downward so b^d≤floor(q/[2(r−1)]). This yields the stated exponent.

Thus the cycle tensor with q slots per edge yields q^(2−o(1)) shared labels by coordinate restrictions, matching the local dimension bound q² at the exponent level. For a planar convex polygon with its sites in boundary order, the resulting cycle cost per shared bit tends to perimeter/2, now with a direct support construction for all fixed r. The interior-copy theorem is stronger than inserting another vertex into this masked cycle, whose perimeter will generally change.

Replay: node replay.js checks the arithmetic masks for r=3,4,5, and every permissible fixed-point count for panel orders 2 through 11, including that the ordinary triangle count stays fixed.
