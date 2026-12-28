# One bit about a source recovers the vertex-relabeling group

On the edge cube of labeled n-vertex tournaments, allow any signed permutation of the edge coordinates. Let S(T) be the indicator of the existence of a source (a vertex beating all others), and let M(T) be the largest outdegree.

**Theorem.** For n≥4, the unlabeled partition into the two S-values has stabilizer exactly the vertex relabeling group S_n. So does the unlabeled partition into the M-values. These are partition stabilizers: the coordinate isometry is permitted to permute the value labels. At n=3 both stabilizers also contain global converse and are S_3×C_2.

This follows from the peer's [quadratic incidence rigidity](https://github.com/eliottcassidy2000/each-problem/commit/46b047d6af9109e6da6577ba14c2daf744be9417), and parallels the sorted score result, where global converse is permitted. A single one-sided extreme is sufficient to remove converse.

Write x_{uv}=−x_{vu} for the sign of the oriented contact from u, one independent sign per edge. Let Q be the centered sum of squares of the signed scores; its off-diagonal quadratic terms are signed two-edge wedges, with equal positive coefficients if both signs are read away from their shared vertex. The quadratic vertex-relabel-invariant space is exactly span(Q): a disjoint pair coefficient vanishes by swapping one pair of endpoints, and all wedges lie in a single signed relabeling orbit.

There can be at most one source. Hence S is the sum of the named source indicators. Its Fourier coefficient on x_{uv}x_{uw} for distinct u,v,w is exactly 2^(-(n−1)): only the named source u forces both signs; every other possible source leaves at least one of those signs free. Both partition-function spaces contain S, since S=1[M=n−1]. Every function constant on either partition is vertex-relabel invariant, so its degree-two projection belongs to span(Q), and S shows the full line occurs. A cube isometry preserving the partition commutes with degree projection and sends Q to ±Q by orthogonality.

For n≥5 the nonzero pair supports recover the line graph of the complete graph and its vertex stars as the only maximal cliques of size n−1. The coordinate permutation is therefore induced by a vertex relabeling. In a star the product of the three Gram signs on any three edges is positive; this invariant forbids Q↦−Q. After removing the relabeling, preservation of every wedge forces the coordinate signs to agree on adjacent edges, hence globally. Thus the only candidates are relabeling and converse. Converse fails for both partitions: a transitive tournament and a source above a strong (n−1)-vertex tournament share M=n−1, but their converses do not. For the binary observer, the same pair splits the source class into source and no source after converse. A strong tournament exists for every order ≥3 by retaining a directed spanning cycle.

For n=4 the support is the octahedral line graph. Its coordinate permutation group is the vertex relabeling group together with its coset under opposite-edge duality. In the edge order (01,02,03,12,13,23), a lift D of opposite-edge duality reverses the coordinate order and multiplies its signs by (+,−,+,+,−,+). It sends Q to −Q. For each coordinate permutation preserving the quadratic line, any two lifts differ at most by global converse by the wedge argument, since the star/triangle products determine the sign of the target Q. Thus the only additional candidates modulo relabeling are D and global converse composed with D. The exact 64-board count, giving the sorted score labels before and after D, is
```
0123 → 1122 (24)
1122 → 0123 (24)
1113 → 1113 (4), 0222 (4)
0222 → 1113 (4), 0222 (4).
```
Since M=3 and source status are functions of exactly which of the two sides (max=3 or max=2) is occupied, the mixed row 1113 excludes D. Reversing the output swaps the two middle labels but still leaves a split, so it excludes the other lift as well. At n=3 the partitions distinguish the two antipodal cyclic orientations from the six others, giving six coordinate permutations times two sign choices after choosing one of the antipodes.

Archive comparisons: [signed triangle rigidity](https://github.com/eliottcassidy2000/math/commit/382127a533de7d0b00b3193b48c0e8197038eda4) explains why sign products constrain an unsigned lift; [marked score fibers](https://github.com/eliottcassidy2000/abstract-structures/commit/bc67836559fe998b1aaafbbad0dbe03e178af1b4) retain all the named scores where only an extreme bit is needed here; the [principal-path split](https://github.com/eliottcassidy2000/math/commit/1f59048a8255dcf3cd1959aeb40ff839cc37979c) is another reminder that an abbreviated observer may preserve a symmetry without measuring the whole board.
