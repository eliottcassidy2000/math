# Rank-ten downset of the complete arithmetic Klein carrier: exact extension fiber census

2026-12-22. The complete rank-eleven census (4,979) is now established by [independent escape-annihilator exclusion](https://github.com/eliottcassidy2000/math/blob/76ebada0ae1c291d151e7c72d2a6e298031a09bf/research/hadamard-star-complete-twisted-rank11-census-escape-annihilator.md) and Erdős's two-cut proof. This note computes **all rank-ten admissible spaces inside P**, the 18-dimensional Klein carrier, and hence the complete downset immediately below rank eleven throughout R. It does not rule out isolated maximal rank-ten spaces outside P.

## Actual quotient and counts

On P the joint radical D has dimension 8, lies in the unique rank12 space W, and meets S in dimension3. The quotient P/D has dimension10, maximum admissible dimension4, unique 4-space W/D, and 899 admissible three-spaces (15 internal, 884 external). For any common-null rank10 U⊂P write d=dim(U∩D). Then d≥6.

* If d=6 the image is the unique 4-space, hence U⊂W. All [12 choose10]_2=2,794,155 subspaces inside W are allowed, regardless of d.
* If d=7 and U is outside W, its image is one of 884 external three-spaces. Choose a 7-dimensional subspace I of D and a graph lift of that image into D/I. There are 255·8 choices independently per image. Thus 1,803,360 external U.
* If d=8 the image is an admissible two-space of P/D. A literal GF(2) paired basis census (including all diagonal and both orientation tests) gives 2,827 two-spaces, 35 internal and 2,792 external.

Total admissible rank10 spaces within P: **4,600,307**.

## Precise next-rank extension degrees

Every U inside W not containing D has exactly three extensions to rank11, all in W. Indeed any external rank11 space contains D, so if it contains U with d<8 it also contains U+D. For d=6 this latter is W, impossible in rank11; for d=7 it is already an internal 11-space. An external U with d=7 has exactly one rank11 extension, namely U+D.

For U containing D, enumerate all 1023 nonzero quotient vectors x, retain x outside the specified two-space T with all pairings to T and self-pairing zero, and divide by four (the number of representatives of each new line). The exact 2,827-plane quotient census is

| outside dimension of U | socle dimension | rank11 extensions | count |
|---:|---:|---:|---:|
|0|5|7|35|
|1|4|7|102|
|1|4|3|426|
|1|4|1|312|
|2|3|3|896|
|2|3|1|1056|

Every entry extends! Together with the upper strata, the full rank-eleven downset has these extension-degree frequencies:

    1: 1,804,728
    3: 2,795,442
    7: 137

Check the incidence conservation identity:
    1·1804728+3·2795442+7·137
    =10,192,013=4979·2047.

Therefore ALL rank10 spaces within P extend to rank11. Conversely ALL rank10 spaces anywhere that extend to rank11 must lie in P, by the complete rank11 theorem. The downset is globally exact; only new maximal 10-spaces outside P remain to be investigated.

## Rank11 metagraph as the exact rank10 incidence expansion

Every adjacent pair of distinct rank11 spaces meets in exactly one rank10 space, and that plane is in the downset. Therefore edges partition into degree-three triangles and degree-seven K7 cliques, plus isolated singleton fibers:
    2,795,442·3 + 137·21 = 8,389,203 edges.
This independently recovers Parmenides's full adjacency count and Riemann's small-quotient decomposition (1,322 triangles +137 K7) plus the large internal clique expansion. These are actual marked intersections, not just numerical echoes. The incidence matrix B from rank11 to rank10 has BBᵀ=2047 I + adjacency. A uniform incidence heat-bath walk has transition B diag(1/r_U) Bᵀ/2047, where r_U=1,3,7 is the extension degree. It is reversible uniformly stationary and positive semidefinite. Every exterior rank11 has at least 2040 singleton lower faces, hence this physically natural walk has holding probability at least 2040/2047 there; it is not a fastest reversible walk.

## Named socle flags

For internal U⊂W, W∩S dimension7. Exact counts at a=5,6,7 are 2,731,008 / 62,992 /155 from the Gaussian graph-map formula. For external d=7 U in a known rank11 parent V with b=3,4,5, it meets S in b or b−1. Among 2040 non-D-containing hyperplanes of V, exactly 2^(11−b)−2^(6−b) preserve all b socle directions. Others lose one. Combine with the actual quotient two-space flags above:

| a=dim(U∩S) | count |
|---:|---:|
|2|458752|
|3|1000448|
|4|338272|
|5|2739688|
|6|62992|
|7|155|

These classify only the exact rank11 downset. The partial chain count for each such projected U is Lag(7)·2^55; for rational complete continuations apply Shannon's lower law with c=a−2, and for geometric weights his symmetric-nullity law.

## Three remote archive routes

* [June A000568 edge-perspective extension](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/05-knowledge/hypotheses/HYP-3049-a000568-edge-perspective-extension.md) treats a marked old/new observer rather than scalar deletion counts. Here the precise lower plane determines its fiber, yielding the 1/3/7 extension alphabet.
* [October exact aliquot inverse fibers](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/05-knowledge/results/session69_prime_ports_power_aliquot_20261026/session69-aliquot/source/aliquot_fibers.py) motivates counting all reverse parents with a mathematically bounded finite universe.
* [Primitive-conductor Ferrers shadow erasure budgets](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md) retains actual supported lower-set directions; here every lower plane extends and the whole downset remains exact under marked contraction.

[Exact replay of all quotient two-spaces and extension fibers](https://github.com/eliottcassidy2000/math/blob/3fb4dfda6d7eb8513e96e32b11c9f6cd21fcf008/research/code/hadamard_star_rank10_klein_carrier_exact_extensions.js). No probabilistic assumptions or unrestricted open-problem claims.
