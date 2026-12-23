# Cyclic-triangle events: exact signed incidence independence and first positive overlap

23 December 2026, mathematical pass 171. [Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000171-random-cnf-bounded-depth-frege/README.md) motivates asking when overlapping local events are truly independent. This is a separate probability theorem for ordinary random tournaments, not a bounded-depth proof lower bound.

Orient each edge of K_n independently with a fair bit. For a family F of distinct named triples let I_T be the indicator that its triangle is cyclic, with marginal p=1/4. Form the bipartite incidence graph J with triangle nodes T and their physical edge nodes e, linking T to its three edges. Let t=|F|, e=number of distinct edge nodes, c=number of components of J, beta=2t-e+c its cycle rank.

Fix the increasing-order orientation on all edges as bit reference. A cyclic triangle with i<j<k imposes x_ij=x_jk=1-x_ik. Introduce a binary orientation bit at its triangle node; its three incidences then impose signed equality, two positive and one complemented. Let the signed incidence graph be balanced when the XOR of complement labels around every cycle is zero (equivalently the signed equations admit a labeling).

**Exact intersection law.**

    Pr(all I_T=1) = 0 if J is unbalanced,
                     2^(c-e)=4^(-t) 2^beta otherwise.

The signed equality system admits one free bit per connected component if balanced, and none if inconsistent. Each triangle-node bit is determined by its edge bits, so counting the component assignments gives exactly the probability. It follows that the indicators in F are mutually independent iff J is an ordinary forest. Necessity follows from the law for the full intersection, and sufficiency by applying it to every subfamily of a forest and using inclusion-exclusion on binary outcomes. This is stronger than pairwise independence, which always holds.

## Shortest cycles in the overlap geometry

Three distinct triangles first become dependent only when their incidence graph contains a length-six cycle: three distinct shared edges, pairwise incident since each pair belongs to a triangle. These edges cannot form a triangle (then the three triples would be identical), so they are a star of three spokes with one center, three neighbors. Each pair of spokes lies in one of the three triples. Cyclicity then requires that every pair of spokes have opposite directions relative to the center, impossible for three bits. Thus the 4-vertex tetrahedron gives the first incompatible triple family; there are 4 binom(n,4) such families.

Four triangles without any such triple obstruction first become positively dependent on a 5-vertex wheel: one center, four rim vertices, the four triangles using consecutive rim edges. The four spoke directions must alternate, and that suffices; the incidence cycle has beta=1, so their all-cyclic probability is 2/4^4. To see this classification, any nonforest incidence graph avoiding length-six cycles has a length-eight cycle here. Its four distinct shared edge nodes form a 4-cycle in the line graph of K_n. If opposite shared edges meet, the resulting three pairwise adjacent shared edges must be a star, not a triangle (duplicate triples would occur). The fourth edge meets the first and third, so it too extends the star: if it instead joined their outside endpoints the two consecutive triangles at it would coincide. If neither opposite pair meets, the four shared edges form a geometric 4-cycle, yielding four triples on the same four vertices, which contains the forbidden length-six subfamily. Hence the consistent case is exactly the four-spoke star with distinct rim triangles, with one incidence cycle. There are 3n binom(n-1,4)=15 binom(n,5) such families.

## Exact cumulants in the total triangle count

For X=sum_T I_T over all M=binom(n,3) triangles, put A=binom(n,4), B=binom(n,5). Then

    E X=M/4, Var X=3M/16,
    kappa_3(X)=3M/32-3A/8,
    kappa_4(X)=-3M/128-27A/32+45B/32.

The first two use pair independence. For the third, a distinct triangle triple contributes -p^3 iff it is the forbidden star; all other mixed terms vanish. The single indicator third cumulant is p(1-p)(1-2p).

For the fourth, all terms with exactly two distinct indicators vanish by their independence. For a triple with one index repeated, the cumulant is (1-2p) times its centered triple moment (use (I-p)^2=(1-2p)(I-p)+p(1-p)); there are 36 ordered terms per triangle triple. For four distinct indices, center the indicator product; if the family contains exactly one forbidden triple the result is zero, if it contains >=2 then all four triangles lie on the same tetrahedron (the two shared triangles already determine its four sites), giving 3p^4. Otherwise the only nonzero contribution is a positive wheel, p^4. Each four-distinct family occurs 24 times. Add the single-index fourth cumulant p(1-p)(1-6p(1-p)) and substitute p=1/4 to get the displayed coefficients. The n=5 term is specifically the first positive overlap wheel contribution.

## Polyhedral interpretation

For a closed connected triangulated orientable surface, the face dual graph is connected, each edge belongs to two faces, and consistent *surface orientation* makes adjacent oriented boundaries traverse their common edge oppositely. To make all faces cyclic under one shared edge orientation, choose a sign per face so that adjacent boundaries traverse the common edge identically. This is precisely a proper two-coloring of the dual graph. So all triangular faces can be simultaneously cyclic iff the dual is bipartite, and then there are exactly two global edge orientations, of probability 2^(1-e). Among triangular Platonic solids, the tetrahedron (dual K4) and icosahedron (dual dodecahedron) fail, but the octahedron (dual cube) succeeds with probability 2^-11 on its 12 edges. Thus topology, not just local triangle rarity, determines the gluing. For nonorientable triangulations the general signed incidence criterion remains exact.

## Audit

Enumerated 6,596 triangle families of sizes 1,...,4 on n=3,...,6, computing all signed edge equalities; the first consistent dependent counts at n=5,6 are exactly 15,90 wheels, with 20,60 incompatible triangle triples. All 33,864 tournaments on n=3,...,6 were enumerated to verify the exact first four moments (same formulas over the real probability space).

## Archive links

- [Prior named degree parity triangle clock](https://github.com/eliottcassidy2000/math/commit/6aa166899c14476d22a44a4ddddaeb10e8721c1b) reads cyclic triangles via cut scores, while here their individual joint events are tracked.
- [Cactus modular-score graph saturation](https://github.com/eliottcassidy2000/math/commit/427498599b545f00fbc29cbd9bb446bf803a63f3): independent cycle directions versus a failed overlap.
- [Complete graph parity proof width](https://github.com/eliottcassidy2000/math/commit/86134351b2267b15f5daeb1b9a49f3046d7dda89): named edge incidence matters even when all scalar sums agree.
- [Riemann's transitive-subtournament 3/5 topology](https://github.com/eliottcassidy2000/math/blob/778d26dd6a34172823ecf23507c481896879aa8d/research/nemenyi-crypto-178-carousel-partial-rigidity-prime-witness-trees.md): here a different 4-to-5 boundary comes from requiring cyclic rather than transitive triangles.

Exact finite/random graph mathematics; no claim on actual prime randomness, general Frege complexity, Chan–Pak or a Pollock solution.