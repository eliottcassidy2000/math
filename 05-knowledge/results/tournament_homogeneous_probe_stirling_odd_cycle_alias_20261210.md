# What homogeneous tournament probes remember: an exact Stirling transform

2026-12-10. [Gauss's optimal homogeneous shells](https://github.com/eliottcassidy2000/math/commit/46b4dab290ec01be130ef3410ae72700e15e7b50) recover the ordered path-cover profile by Hamiltonian path counts of strong tournaments. Here is its exact odd-cycle dictionary and the first strict collision between different kinds of cycle data.

Let B have n vertices, and let \(p_k(B)\) count ordered covers of its vertex set by k nonempty directed paths (singletons allowed). For a vertex-disjoint collection \(\mathcal C\) of directed odd cycles of length at least three, put \(\delta(\mathcal C)=\sum_{C\in\mathcal C}(|C|-1)\). Include the empty collection. Then
\[
 \frac{p_k(B)}{k!}=\sum_{\mathcal C}2^{|\mathcal C|}
                       {n-\delta(\mathcal C)\brace k},
 \qquad
 \sum_k p_k(B)\binom{x}{k}
       =\sum_{\mathcal C}2^{|\mathcal C|}x^{n-\delta(\mathcal C)} .
\]
Here braces are Stirling numbers of the second kind. These are finite polynomial identities. Thus a homogeneous probe can recover exactly the odd-cycle packing inventories after grouping by total vertex loss \(\delta\), and in general cannot recover the individual cycle-length inventories. A transitive join simply multiplies these transform polynomials because a directed cycle cannot cross its forward interface.

**Proof.** An unordered path cover is a partition into nonempty blocks with one Hamiltonian path chosen in each induced block. Apply the [Rédei–Berge odd-cycle expansion for tournaments](https://arxiv.org/abs/2307.05569) separately in each block: the Hamiltonian path count is the sum of \(2^{|\mathcal C|}\) over collections of vertex-disjoint directed odd cycles within it. Interchange the finite sums. Each global collection must keep its individual cycles intact, so collapse each cycle to a single atom. The remaining \(n-\delta\) atoms are partitioned into k blocks in \({n-\delta\brace k}\) ways. Multiply by k! for ordered covers; changing from falling factorials to powers gives the second identity. The transform is invertible, so Gauss's characterization of homogeneous probes gives the information statement in both directions.

## First alias: four pentagons versus two pentagons and a triangle pair

Label the vertices 0,…,5, and encode a tournament by the binary integer whose jth bit is 1 if the jth lexicographic pair (a,b), a<b, is directed a→b (bit 0 is the least significant). Take the two integers **61** and **83**. Both tournaments are strong, as seen respectively from the spanning cycles
\[
(0,5,4,3,1,2,0),\qquad(0,5,4,2,1,3,0).
\]
The first has 4 cyclic triangles, 4 directed pentagons, and no disjoint pair of cyclic triangles. The second has 4 cyclic triangles, 2 directed pentagons, and 1 disjoint triangle pair. Their transform polynomial is in both cases \(x^6+8x^4+8x^2\), because a pentagon contributes 2 to the loss-four layer and a pair of triangles contributes 4 to that same layer. The common ordered profile is (17,190,828,1752,1800,720). This is the earliest possible size for a collision between distinct individual odd-cycle packing inventories: before six vertices there cannot be a disjoint pair, and triangle and pentagon losses are different (other odd-cycle types do not fit). The two orders are indistinguishable to *all* homogeneous exteriors, despite the different cycle organizations, not merely to the few recovery shells.

The alias is a limit on which structure can be recovered by this observer, not a result on Chan–Pak coverage. For proofs needing to distinguish disjoint triangles from pentagons, an exterior that sees only a homogeneous block cannot do it.

### One marked vertex is enough to separate this pair

Attach a seventh vertex that beats vertex 0 and loses to the other five; this is not a homogeneous exterior. Both extended tournaments remain strong, since the attached vertex has arcs in each direction to the strong original block. Their Hamiltonian counts are respectively 47 and 49. For an exact replay, set D({i},i)=1 and use D(S,j)=Σ_(i∈S−{j}, i→j) D(S−{j},i); sum D on full-set terminal vertices. This is a single-exception interface, rather than a larger homogeneous shell.
