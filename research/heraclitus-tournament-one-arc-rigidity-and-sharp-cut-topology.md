# One arc can erase carousel symmetry; m arcs are needed to change its topology

This extends the [five-point chord example in Parmenides's slope model](https://github.com/eliottcassidy2000/abstract-structures/blob/f82e320c8df7e8a56dfc110c30adffa5aa152414/abstract-concepts/brier240-shared-exponents-and-tournament-slope-topology.md). The two thresholds address different retained structures. No prime-cover or Moore existence claim follows.

## Canonical inverse for every regular tournament

Let T be an odd-order regular tournament on 2m+1 vertices. Reverse any one arc u→v to produce T'. Then u is the unique vertex of outdegree m−1 and v the unique vertex of outdegree m+1; all others retain degree m. So the edit can be canonically undone in T': reverse the arc from its unique highest-degree vertex to its unique lowest-degree vertex.

Consequently the automorphism group of T' is exactly the pointwise stabilizer of u and v in Aut(T) (as a permutation group). Two one-edit outputs of a fixed T are isomorphic iff the original oriented arcs belong to the same Aut(T)-orbit. More generally, if two outputs from different regular input tournaments are isomorphic, their inputs were isomorphic by the same canonical repair. This holds for every regular tournament, not just doubly-regular examples.

## Sharp topology barrier, independent of which regular tournament

For any nonempty proper A of size k, regularity implies the cut has exactly k(2m+1−k)/2 arrows in each direction: sum outdegrees over A and subtract its internal k(k−1)/2 edges. Disconnecting strong reachability requires the condensation of the edited graph to supply a nonempty proper set with all cross-arcs one way. Thus at least m reversals are necessary, and reversing all incoming arcs at a single vertex makes it a source using m reversals. With exactly m reversals the relevant cut must have a singleton on one side (the only minima of k(n−k) for n≥5), and the reversal set is forced.

The induced tournament off that singleton is strongly connected for m≥2. In a cut of the remaining vertices choose the smaller side A of size k≤m. Before removing the singleton there were k(2m+1−k)/2 arrows in each direction across A, and removal deletes at most k in either direction. The lower bound k(2m−1−k)/2 is positive. Therefore at first topological exit the strong components have sizes 1 and 2m, ordered as a two-element chain. There are exactly 2(2m+1) labeled minimal edits, one making each vertex a source and one making it a sink; distinctness follows because the remainder is strong and has at least four vertices. Below that radius the reachability topology is indiscrete. This is a sharp edit theorem, not just a lower bound against particular perturbations.

## Carousel: exactly m different one-edit outputs

On Z/(2m+1), orient a→a+d for 1≤d≤m. The common out-neighbor count at an oriented arc of cyclic length d is exactly m−d (rotate to a=0 and compare the two intervals). The d=1 arcs are therefore an invariant directed Hamilton cycle; rotations are all its automorphisms and all preserve the original tournament. The group is C_(2m+1), acting freely on vertices. Hence all one-arc outputs are rigid, and there are exactly m pairwise nonisomorphic ones, labeled by the reversed arc's original cyclic length. For m≥2 all of them retain the same indiscrete topology. The two kinds of minimal topological exit (source versus sink) are each one isomorphism class by rotation, and are different because the other component remains strongly connected. At order 5 there are already two physically distinct rigid one-arc outputs with no topological distinction, while creating any nontrivial open set takes two reversals. At order 3 the two thresholds coincide.

Thus forgetting arcs to reachability can hide a complete collapse of the symmetry group after a single edit, even when the exact safety margin of topology scales linearly. The argument concerns actual automorphisms of the finite tournament; applying the group automorphism operation afterward is a separate process (the trivial symmetry group then stays trivial).

## The unsigned triangles retain the length that topology and symmetry forget

Complementing [Hadamard's Paley-apex face reconstruction](https://github.com/eliottcassidy2000/math/blob/c0a0edb4aa20e679ccfa898b3d91e7e1b319e143/research/elliptic-paley-unsigned-cyclic-face-apex-trace-reconstruction.md), consider the 3-uniform hypergraph of unordered cyclic triples in a one-edited carousel. It already recovers the reversed arc's cyclic length d **from the degree multiset alone**, though the reachability topology and the abstract automorphism group cannot distinguish any of the m outputs.

Rotate the original edited arc to 0→d. The cyclic triples containing it before the flip have third vertex m+1,…,m+d. These d triples disappear. The newly cyclic ones have third vertex 1,…,d−1 and there are d−1 of them. All other triples are unchanged. Thus every chord flip decreases the triangle total by the same one, while toggling exactly 2d−1 triples. The two endpoints each lose one incidence. The original common vertex incidence is D=m(m+1)/2: count all cyclic triples as the total triples minus the transitive triples, whose unique source counts each once, and use vertex transitivity. The new degree multiset is therefore
```
 D−1  with multiplicity d+2
 D    with multiplicity 2m−2d
 D+1  with multiplicity d−1.
```
Even a scalar cyclic-triangle total loses d; the unsigned incidence histogram recovers it. At order 5 the two edit lengths give degree multisets (2,2,2,3,3) and (2,2,2,2,4). A direct check at orders 5 and 7 also gives (0,10) and (0,0,14) disconnected outputs at the successive edit distances up to first topological exit, in agreement with the cut proof.
