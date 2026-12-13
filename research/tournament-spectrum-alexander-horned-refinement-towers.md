# An Alexander-type blind spot in the tournament spectrum

**Proved for a marked combinatorial model; not a wild embedding.** The same nested, named tournaments can carry two graph-refinement towers with identical finite stages and homology maps, but one limit has trivial fundamental group and the other has a nontrivial perfect fundamental group. The distinction survives at any prescribed limiting cyclic-triangle density in `[0,1/4]`.

## What Alexander's example asks us not to forget

In [Alexander's 1924 construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/), the surface is intrinsically a sphere. At each smaller scale the linked horns supply a new obstruction; the exterior is not simply connected, unlike the exterior of the standard sphere. Alexander's argument uses linked branches, not mere branching. Alexander duality also gives zero reduced homology for each complementary component in the ambient three-sphere: their difference is already invisible to ordinary homology. The construction below reproduces this information loss, not Alexander's ambient geometry or the actual fundamental group of his exterior.

The [tournament spectrum](https://github.com/eliottcassidy2000/math/blob/93eeae4f0375dea51f980d1549a7df781a76204f/05-knowledge/results/fermat_tournament_spectrum_colored_topology_fibers_and_circle_limit_20261213.md) distinguishes feedback-arc distance, the collapse of the ordered strong components and the cyclic-triangle coordinate. The [marked Hamiltonian current](https://github.com/eliottcassidy2000/math/blob/c6d565290820d3f5ff980261c8928cb528913a72/research/tournament_reachability_topology_triangle_current_20261213.md) gives a different physical complement move, and the [Möbius invariant](https://github.com/eliottcassidy2000/math/blob/68baf42879eecbba3f4b697c71e45d87ca1a34fc/05-knowledge/results/tournament-refinement-mobius-three-cycle.md) measures the complex of intermediate finite reachability topologies. All of these are valid on the same boards below. None reads an additional attaching word between scales.

## Identical named carriers, different loops

At scale n use a new ordered sum of `2^n` directed triangles, one for each binary word w of length n. Put every new vertex after all the old vertices, and keep a single root vertex first. The named tournament T_n consists of this root and all blocks through scale n, so the inclusions of tournaments are induced and preserve names. A Hamiltonian spine runs through the blocks in order. Each block has one return chord; the strong-component partition consists of the root and the triples. In the unpadded board there are exactly `2^(n+1)−1` cyclic triangles and the feedback-arc distance to a transitive board is the same: each block forces a separate edit, and flipping one arc in each suffices.

Take as marked subgraph G_n the newest cycle blocks, with one root-to-port spoke per block. Use the edges as a graph, not as filled faces. Its based loop group is free on the cycles `x_w`; the spoke is used out and back. Now put two different systems of **based graph maps** on these same graphs and boards:

1. Collapse every loop to the root.
2. Send `x_w` to `[x_(w0),x_(w1)]`, where `[a,b]=aba^(-1)b^(-1)`.

These are realizable graph maps after subdividing each loop; inverses are reversed traversals of a topological edge, not extra tournament arrows. The maps are not graph homomorphisms of tournaments or physical metagraph lines. Form the mapping telescope by gluing the mapping cylinders in order. Every finite telescope retracts to its last graph; every loop and every null-homotopy lies in a bounded-height piece. Thus van Kampen identifies limit pi_1 with the direct limit of the displayed free-group maps. The same bounded-height argument works for homology.

In case 1 the limit group is trivial. In case 2 the maps are injective: a reduced word in the parents has blocks that are nonzero powers of parent generators; adjacent different parents map into free factors on disjoint pairs of children. Each commutator has infinite order, so the free-product normal form cannot vanish. Still, each parent goes to a commutator at the next level. Thus the nontrivial direct-limit group equals its commutator subgroup; in particular it has no nontrivial solvable quotient. In both towers the maps on H_1 are zero, H_i for i≥2 vanishes at every finite stage, and the limit has no reduced homology. Even the extra maps can agree for any prescribed finite prefix: use the commutator rules through that prefix, then either continue or collapse all subsequent maps.

## Sharp resolution of the hidden loop

After d commutator refinements one original loop is a balanced commutator on `2^d` distinct leaves. It belongs to lower-central weight `2^d` by the commutator rule for lower-central subgroups. Hence **every** nilpotent group of class below `2^d` kills it. The required class is exactly `2^d`: in upper unitriangular matrices of size `2^d+1` over the integers, label the leaves, in order, by `I+E_(i,i+1)`. Then
```
[I+E_(a,b), I+E_(b,c)] = I+E_(a,c)    for a<b<c.
```
Induction gives `I+E_(1,2^d+1)`, not the identity. The matrix group has class `2^d`, by the superdiagonal filtration and this same computation. It does not give a solvable quotient of the infinite limit; it is an exact finite-depth detector. At depth two, `[[x1,x2],[x3,x4]]` already escapes every class-three probe but is visible in the five-by-five test. Depth here counts attaching maps, not elementary chord flips.

## Position on the transitive-to-intransitive spectrum

Without padding the marked tower has triangle density tending to zero, even though the link of loops can stay nonabelian. In fact it can sit at *any* target density rho in `[0,1/4]`. At each stage append a new pad so large that all earlier vertices and all newly marked triangles together are a vanishing fraction. Within this pad use an ordered sum of one odd-size regular cyclic tournament occupying fraction `(4 rho)^(1/3)` and a transitive block occupying the remainder. No cyclic triple crosses ordered-sum boundaries. A regular tournament of odd size m has exactly `m(m²−1)/24` cyclic triples, by subtracting `m binom((m−1)/2,2)` transitive triples from `binom(m,3)`. Rounding and the smaller earlier stages give the desired limit. The two models still have identical named full tournaments at every level and identical marked graphs. In particular, every actual finite-board statistic, not just the chosen density, agrees between them.

**Next test.** Find a canonical source of refinement words in the actual marked metagraph, for example from two different fillings with the same directed boundary and compatible basepoint ports. The construction proves a precise blind spot of the forgetful spectrum; it does not supply those canonical words, assert that the tournament embeds wildly in three-space, or identify its usual finite reachability topology with a sphere.
