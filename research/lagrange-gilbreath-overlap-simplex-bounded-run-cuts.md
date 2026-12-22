# Full overlap simplex: exact interval-read distance is a bounded-run cut

**Proved in the full positive integer completion model.** Extend the [one-unit cyclic interval theorem](https://github.com/eliottcassidy2000/math/blob/45953a903d93000fd346304cdfe2baa6b5bdb01f/research/erdos-gilbreath-actual-three-gap-full-simplex-and-interval-budget.md) and [general periodic-overlap simplex](https://github.com/eliottcassidy2000/math/blob/0877ff6ff50eb5d0ff0ffc6643d92f8ce2df2065/research/weil-gilbreath-periodic-overlap-simplex-and-parity-extinction.md). There are K cyclic classes and total hidden mass C>=1, so the completion parameter x is a nonnegative integer vector summing to C. Exact contiguous-span queries are cyclic interval sums of x after known translations and scalings. We count one informative interval per unordered pair of cyclic boundaries; repeated reports are a separate option.

For an arbitrary fixed bank of intervals, put an edge between the two boundary labels of each query, allowing parallel edges for repeated reports, giving a graph G. Then the minimum Hamming distance of the complete response code is exactly

    d_C(G) = min |delta_G(S)|,
    minimum over nonempty proper S with at most C circular runs.

Here a run is a connected block of S in the boundary cycle. In particular, for C>=floor(K/2) this is the ordinary edge connectivity. The dependence on C matters even for clean information: the exact minimum fixed read count for all completions is

    K-max(1,floor(K/(C+1))).

With t silent wrong reports and e announced erasures, put d=2t+e+1. For d>=2 the exact minimum is ceil(Kd/2) for all C>=1, with distinct boundary pairs possible exactly when d<=K-1. With repeatable reports the formula continues for all d>=2.

## Bounded-run cut proof

With boundaries 0,...,K-1, define the integral prefix potential f_i of a difference x-x' of two states, modulo an additive constant, so its cyclic increment at i is x_i-x'_i. The exact interval response difference for endpoints i,j is f_j-f_i up to a nonzero known scale. It follows that the response distance is the number of bank edges across unequal potential levels.

For a difference of two compositions of C, the total positive cyclic variation of f is at most C. Choose any integer threshold between its minimum and maximum, and let S be the vertices on the upper side. Each entry into S consumes at least one unit of positive variation, so S has at most C circular runs. Every edge crossing this cut has unequal potential coordinates. Thus the response distance is at least d_C(G).

Conversely, if a cut S has c<=C runs, choose f_i=1_S(i). Its cyclic increments have positive mass exactly c and negative mass exactly c. Their positive and negative parts give two distinct compositions of c; add the same nonnegative vector of mass C-c to both. Their response distance is precisely |delta_G(S)|. This proves the minimum formula without a generic rank assumption or a promise that the full simplex occurs among consecutive primes.

## Clean minimum: interleave the connected components

A bank is injective if and only if no nontrivial union of connected components has at most C runs. If it has two or more components, each component must consist of at least C+1 vertices (its number of runs cannot exceed its size). The number of components is therefore at most floor(K/(C+1)), or at most one if this bound is less than two. A graph with m components requires at least K-m edges.

To attain the bound, take m=max(1,floor(K/(C+1))). If m=1 use any tree. Otherwise label the boundaries cyclically by

    0,1,...,m-1, 0,1,...,m-1, ... (C+1 copies),

and append the remaining K-m(C+1) vertices with label m-1. Join vertices of each label by a tree, and no others. Every nontrivial union of labels has at least one run per repeated round (adding extra copies of the last label cannot reduce the original number). Thus every proper union has more than C runs. Exactly K-m queries suffice.

For example on four boundaries, opposite chords (0,2),(1,3) distinguish the four one-unit states, but for C=2 their two components are a hidden cut with two runs: alternation gives distinct completions with the same two reads. Three clean queries are now necessary. This is a minimal failure of reusing the one-unit decoder unchanged.

## Fault budgets

The usual disjoint Hamming-ball criterion for arbitrary unknown erroneous values and marked erasures is minimum distance >=d. This follows by deleting e different positions, and splitting the remaining differences between the two error budgets whenever the original distance is at most 2t+e. It applies to integer-valued reports (not just binary reports). Every singleton boundary cut is eligible because C>=1. Hence every vertex has degree at least d and at least ceil(Kd/2) reads are required.

For 2<=d<=K-1, [Harary's minimal connected graphs](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) give a simple graph of vertex connectivity d and ceil(Kd/2) edges. Its edge connectivity is at least d, so all cuts pass, not only the bounded-run ones. This attains the same lower bound even as C increases. For d>K-1 distinct boundary pairs fail by degree. If repeats are allowed, take parallel copies of a complete graph and a remaining Harary layer. Write d=q(K-1)+a. If a=0 there is no remaining layer; if a>=2 use the degree-a Harary layer. For a=1, K>=4, replace one complete layer plus the remaining unit of degree by two layers of degrees K-2 and 2. All these choices attain ceil(Kd/2). K=2 is a single edge repeated d times; K=3 can use complete layers and, for odd d, an extra two-edge path.

## Scope and source connections

The earlier [fresh-noise cyclic chord code](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/gilbreath-cyclic-repair-exact-fresh-noise-packing.md) already proves the one-unit chord packing law. The new feature here is the exact bounded-run cut criterion and the clean-budget interpolation across every mass C.

Three archive mechanisms:
- [Projective-plane open path splicing](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/projective-plane-open-path-all-fault-length-law.md) separates endpoint coverage from cuts of the full bank; here the endpoint coordinates are exactly the prefix potentials.
- [Fano-heptagon four-chart recovery](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/fano-heptagon-four-charts-sharp-erasure-recovery.md) distinguishes physically distinct face reads from multiple charts offering the same read; here the comparable distinction is repeated physical spans versus distinct boundary pairs.
- [Sparse seam weighted fiber cuts](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/additive_seam_sparse_edge_connectivity_20261213.md) motivates keeping only composable cut shapes rather than demanding every abstract cut: here the allowed number of runs comes directly from the mass budget.

This is a full-simplex readout theorem, not an assertion that all multicell completions are realized by actual consecutive primes or that their apices are distinct. For an apex-only read the minimum can be smaller unless all completion apices differ. It does not prove any uniform leading-prime bound.
