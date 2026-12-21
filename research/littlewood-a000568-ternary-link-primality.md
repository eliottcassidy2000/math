# Synchronized triples: exactly which modules survive?

Consider the fixed tournaments of a prescribed permutation made of k disjoint 3-cycles, with no fixed vertices. The [paired-cycle seam note](littlewood-a000568-synchrony-diagram-six-vertex-seam.md) treats two triples and arbitrary fixed vertices. Here the fixed-point sector has 2^k·8^{binom(k,2)} labeled tournaments. Choosing one uniformly means independent fair internal senses and independent uniform three-bit words between triples. Its link graph has a link exactly at the six nonconstant words (probability 3/4).

## Full modules and transversal modules

The intersection of a module with an individual triple is a module in that directed triangle. It is thus empty, a singleton, or the full triple.

If a module contains a full triple, it must contain every linked triple in full: every vertex of a linked triple sees the first triple nonuniformly. Also, no full triple can coexist in a module with a singleton from a different triple. They would have to be unlinked by the previous observation, but the two unused vertices of the singleton's triple see the singleton oppositely and see the full triple identically. Thus the modules containing full triples are exactly unions of link components.

All remaining nonsingleton modules are transversals, containing one vertex from each triple in a support I with |I|≥2. To pass, every pair in I must be linked and the triangles in I must have the same sense relative to the prescribed phase rotation. Cyclically rebase each chosen vertex to phase 0. With the common sense 0→1→2→0, the cross word from i to j indexed by the target phase minus the source phase must be 1 at phase 1 and 0 at phase 2, and its phase 0 bit is free. This follows by testing against the two unused vertices of each incident triple; the reverse sense interchanges the two prescribed bits. For any nonconstant word there is exactly one relative phase that passes. Hence all the internal conditions are consistency of relative phases on triangles of the complete graph on I. Every triple outside I then requires all its comparison words to the chosen vertices of I to be identical. These tests are sufficient because they enumerate every outside vertex. A common phase shift of the whole transversal preserves all tests.

In particular, a connected triangle-free link graph with k≥3 forces primality with no more tests. Indeed a transversal support would be an edge. It cannot be a module of the link graph: any other vertex adjacent to one of its endpoints is not adjacent to the other (no triangles), so sees one nonconstant comparison word and one constant word. Connectedness supplies such a vertex. A path of rotating triangles thus gives prime tournaments for every k≥3, even though its phase-rotation subgroup is one common C₃.

## The first two losses in the uniform sector

Write P_k for the probability of not being prime in this fixed set. As k→∞,
    P_k = k·4^{−(k−1)} + (3/8) binom(k,2)·8^{−(k−2)} + O(k^4·16^{−k}).
The first term comes from an isolated triple. The second term is a pair transversal: the pair must be linked (3/4), its senses agree (1/2), and after the unique relative shift each external triple must read identical words across the two selected vertices (1/8 independently per external triple). The three common shifts do not give three independent events: they all pass or fail together.

Error control: overlapping isolated-triple events require 2k−3 constant edges. Disconnections with no isolated triple are bounded by Σ_{s=2}^{⌊k/2⌋} binom(k,s)4^{−s(k−s)} = O(k²16^{−k}). Two different pair-transversal events impose two independent three-bit equalities per triple outside their combined support, even if the pair supports meet (three words must then agree). Their intersection probability is at most 64^{−(k−4)}. The intersection of an isolated-triple event and a disjoint pair event is at most 32^{−(k−3)}, by enforcing the isolate and pair conditions only at triples outside the three marked triples. If they share a support vertex the intersection is empty.

For any transversal support of size s≥3, fix the phase at one chosen vertex and sum over at most 3^{s−1} choices of the rest. The probability is bounded by 3^{s−1}4^{−binom(s,2)}8^{−(s−1)(k−s)}: each cross word inside has two specified bits, and outside the support each additional column must match the first one. At s=3 this gives O(k³64^{−k}) after choosing the support. For 4≤s≤k/2 use (s−1)(k−s)≥(s−1)k/2 and sum a geometric majorant based on binom(k,s)≤k^s; the bound is O(k⁴·8^{−3k/2}). In fact this is already o(16^{−k}) since 8^{3/2}>16. For s>k/2 the inner-word condition makes the total exponentially small in k². These bounds establish the displayed estimate.

This is a structural read of the entire (3^k) Burnside sector, not a calculation-free formula for all of A000568. The linked diagram alone suffices in the triangle-free case, whereas an arbitrary diagram needs phase differences on its cliques.
