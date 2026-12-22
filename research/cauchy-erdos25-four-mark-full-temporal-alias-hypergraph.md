# Four marks are necessary and sufficient for an exact full-temporal anonymous thinning alias

Extends [Riemann's three-mark one-time alias and generic two-time reconstruction](https://github.com/eliottcassidy2000/math/blob/81757db2872bd07f42a86a8427c6772efdc7f809/research/riemann-erdos25-all-one-time-threshold-alias-two-time-reconstruction.md). We now remove generic distinctness by exhibiting the sharp obstruction even if the observer sees the *entire continuous-time path*, not just finitely many one-time or two-time thresholds.

Fix n original marks and d=1. A probability mass w_H on hit sets H⊆[n] defines the union response U(S)=Σ_(H:H∩S≠∅)w_H. Uniform independent retention times induce a uniformly random chain S_0⊂...⊂S_n, independent of the ordered retention times. The full path is the corresponding step process of U values.

## Exact four-mark alias with all 15 atoms positive

Use four marks, and let the weights below be in units of 1/45, indexed by the nonempty Boolean bitmasks 1,...,15 (vertex 1 is the least significant bit):
    
    A = (3,3,3,3,3,3,3,3,3,2,4,2,4,5,1)
    B = (3,3,2,3,3,3,4,3,3,3,4,2,4,4,1)

Their union values coincide at all ranks except the identity of the two high pairs:

    empty 0; every singleton 24;
    A: pairs 12,13 have 37, all other pairs 36;
    B: pairs 12,34 have 37, all other pairs 36;
    every triple 42; full 45.

These follow by direct integer summation; all atom weights are strictly positive. The two high-pair graphs are respectively adjacent versus disjoint edges, so no permutation aligns the two marked laws.

A maximal flag has a uniformly random pair at rank two, hence its observed value sequence is (0,24,37,42,45)/45 with probability 1/3 and (0,24,36,42,45)/45 with probability 2/3 for BOTH banks. All 24 chains at n=4 were enumerated: eight and sixteen in the two categories. Independent ordered uniforms supply the same timing law; therefore **every finite-dimensional distribution, every joint threshold expansion, and indeed the complete path laws agree**. All jumps are strictly positive, so hiding zero-duration or invisible jumps is not needed.

## Sharp minimality: three marks cannot alias completely

For fixed n≤3, suppose two full laws agree temporally. One-time marginals at all p recover the multiset of U values by subset cardinality: their probabilities are expansions in the linearly independent degree-n Bernstein polynomials. Two-time laws over all 0<p<s<1 similarly identify the number of nested pairs S⊆T with prescribed cardinalities and prescribed U(S), U(T). The basis
    p^a(s−p)^(b−a)(1−s)^(n−b), 0≤a≤b≤n
is the homogeneous degree-n multinomial Bernstein basis on the two-dimensional simplex, hence independent. This recovers the colored incidence counts from singleton rank to pair rank, even when values repeat across ranks.

At n≤2, singleton multiset and full value already suffice. At n=3 color each vertex by its singleton value and each edge by its pair union value. If singleton colors are all distinct, the recovered number d_i(c) of edges of color c incident to vertex i determines every edge indicator:
    1[ij has color c]=(d_i(c)+d_j(c)−d_k(c))/2.
If exactly two vertices share a color, the distinct vertex's color-specific degrees determine the multiset of its two edges, and the remaining edge color follows from the pair multiset. Relabeling the equal vertices aligns everything. If all singleton colors agree, any permutation of the three edges is induced by a vertex permutation, so again the pair multiset suffices.

Thus all U values on the Boolean lattice align up to a permutation, and Möbius inversion of m−U([n]∖A) recovers all hit-set atoms. This proves minimality of n=4, with total mass m=1 fixed even if some atoms vanish. Unlike the generic reconstruction theorem, this proof permits repeated union masses.

## General family: the invisible hypergraph at a single rank

For n≥4 and 1≤k<n, choose any k-uniform hypergraph E on [n]. Start from integer weight c on every nonempty hit atom (m=(2^n−1)c) with c>|E|; prescribe
    U(S)=c(2^n−2^(n−|S|))+1[S∈E].
Define the hit weights by Möbius inversion. Relative to the baseline, each perturbed union value changes any individual weight by at most one, and there are |E| perturbations. Thus all nonempty weights remain positive, empty weight zero and total m unchanged. Normalize by m. Every rank has a constant union response except k, where the maximal flag sees a uniformly random k-set. Therefore the whole anonymous temporal law depends on E only through |E|. Hypergraphs of the same edge count, even if maximally nonisomorphic, yield exactly indistinguishable full-temporal laws. This is an information-theoretic obstruction to using anonymous retention paths as a complete structural dictionary. A named centered mark transform, as in [Hardy's theorem](https://github.com/eliottcassidy2000/math/blob/19e51267cc198651300af65aeeb4a8b9cf035b2f/research/hardy-erdos25-named-thinning-transform-and-exact-cross-retention-covariance.md), is genuinely more informative.

## Fresh archive mechanisms

- [June S660 tournament deck derivative atlas](https://github.com/eliottcassidy2000/math/commit/b1566ea7f1e535bbf485655995a292c9cb7bd47a): raw vertex decks and scalar aggregates collide; named deletion-loss profiles recover additional structure. Here even the entire random flag deck can collide when all variation lies at a single rank.
- [March S48 k-uniform hypergraph Burnside enumerator](https://github.com/eliottcassidy2000/math/commit/dc29df04e3e5993ca0493e041e1c65d89a67c530) counts unlabeled carriers rather than just edge totals. The construction makes every one of those edge-count fibers a thinning-path indistinguishability class.
- [March S178 tournaplex face-map exploration](https://github.com/eliottcassidy2000/math/commit/0f700a8e2aefd4bf9444da70d3e55f953a43789c): deleting a named vertex retains a succession of faces, unlike counting the faces independently. Here a random *unlabeled* maximal flag observes at most one face of each rank, so it cannot detect all simultaneous relationships within a rank. No homology equivalence is claimed.

This is an exact abstract finite-law obstruction. It is not an arithmetic counterexample to Erdős #25; the delayed-extra mass still needs an actual arithmetic realization.
