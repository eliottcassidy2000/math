# The H<=3 tournament chamber carries the binary cube's three-cycle lattice

[Shannon's permutohedral retraction](https://github.com/eliottcassidy2000/each-problem/commit/faf66f85ec068a3d4a4fbb4b75d5551501ce3953) identifies the induced cubical H<=3 tournament sublevel X_n with the permutohedral subcomplex K_n of ordered set partitions with block sizes <=3 and at most one triple. This gives an unexpected *integral* cubical dictionary, including the complement quotient.

Let I^n be the n-cube with its ordinary cellular chains C_j. For n>=4,
```
H_2(X_n; Z)  ≅ C_4(I^n; Z)/∂C_5(I^n; Z)
             ≅ ker(∂: C_3(I^n; Z) -> C_2(I^n; Z)).
```
In particular H_2(X_n) is free abelian with rank
```
r_n = 2^(n-3) binom(n,3) - 2^(n-2) binom(n,2)
      + n 2^(n-1) - 2^n + 1.
```
It is the third reduced skeleton cycle group of the *vertex-address cube*, not the tournament's ambient binom(n,2)-dimensional orientation cube. Since X_n is simply connected, this is also pi_2(X_n).

The complement involution acts by **minus** the cube's central reflection on this group. Its trace is -1. For the free complement quotient Y_n=X_n/(T->T^op),
```
H_2(Y_n; Z) ≅ Z^((r_n-1)/2).
```
Thus the integral quotient introduces no degree-two torsion despite pi_1(Y_n)=C_2. The n=4 case has r_4=1 and zero quotient H_2; the n=5 case has r_5=9 and quotient rank 4.

## 1. Relative cells turn the permutohedron into a cube

Let P_n be the full convex permutohedron. It is contractible, and K_n contains its whole two-skeleton. Therefore
```
H_2(K_n) ≅ H_3(P_n,K_n) = C_3(P_n,K_n)/∂C_4(P_n,K_n).
```
Every missing three-cell has exactly one block of four sites, all other blocks singletons. Every missing four-cell has a block of five, or a four-block plus one pair, or two triples. (Dimensions are sums of block sizes minus one.) All boundary faces of the two-triple type are in K_n, so that type has zero relative boundary.

Give every four-block A its canonical orientation using increasing labels, independently of the spectator order. The boundary of a four-block-plus-pair identifies its two relative three-faces where the neighboring spectator pair is split in opposite orders; all other facets are already in K_n. The signs on the two relative faces are opposite by the product orientation. Thus quotienting by these relations forgets the ordering of all spectator singletons on either side of A, and no more. A remaining generator is a four-element variable set A, with each spectator assigned LEFT or RIGHT. This is precisely a four-face of I^n, with fixed bit 0 on LEFT, 1 on RIGHT.

Now consider a five-block S={s_1<...<s_5}. Its relative boundary has only the ten facets obtained by isolating one of its sites at the left or the right of the remaining four-block. With the canonical tangent orientation e_(s_i)-e_(s_5), i=1,...,4, the outward normal for a right singleton s_i is the positive projection of e_(s_i); for a left singleton it is the negative projection. Comparing with the increasing-label tangent orientation of the remaining four-block gives sign (-1)^(i-1) on the right and its negative on the left (also for i=5, by subtracting the last tangent column). Consequently the relative boundary is exactly
```
sum_i (-1)^(i-1) (four-face with s_i=1 minus four-face with s_i=0).
```
This is the oriented cube boundary of the corresponding five-face. The identifications are integral, and the spectator-swap relations are differences of two basis elements, so the presentation gives the claimed cokernel without any missing saturation condition. Exactness of the contractible cube complex identifies it with im ∂4=ker ∂3, free of the stated rank (alternating sum of the ranks of C_0,...,C_3 plus 1).

## 2. Complement acts by minus central reflection

The block retraction need not be equivariant as a literal pointwise deformation. However, the resulting permutohedral model's induced complement on homology is the reversal of all ordered blocks and internal labels. To justify this, collapse each three-cube of cyclic-triple orientations onto its *hexagonal disk* by a complement-equivariant boundary projection: the six transitive vertices are mapped to the corresponding hexagon vertices, transitive edges to boundary edges, and both cyclic vertices to the hexagon center. Extend equivariantly over the cube, triangulating its boundary and coning to the center; each triangle map is linear into the convex hexagon. For products with spectator swaps take the product of maps. On overlaps the maps agree on common transitive faces. The map is homotopic relative to transitive boundary to the earlier retraction followed by its disk identification, since both map to the convex disk, so it is a homotopy equivalence. Complement induces block reversal on the permutohedron model.

On a four-block the central reflection is minus the identity in its three-dimensional tangent space, of orientation sign -1. Spectator bits are exchanged 0<->1. The cubical four-face central reflection instead has orientation sign (+1) because there are four free directions. Hence the homology action is the negative of the cube reflection action on C_4/∂C_5. This also agrees with the n=4 sphere antipodal action, whose degree is -1.

To compute trace use the exact sequence
```
0 -> ker ∂3 -> C_3 -> C_2 -> C_1 -> C_0 -> Z -> 0.
```
Central reflection has trace zero on C_0,...,C_3 for n>=4, since no such face is setwise fixed (each has at least one spectator bit). It acts trivially on Z. Thus trace on ker ∂3 is +1, and trace on H_2(X_n) is -1. The rational invariant dimension is (r_n-1)/2.

## 3. No integral torsion in the complement quotient's H_2

Write G=C_2. In degrees 0..3 the cube chains C_j are free Z[G] modules: reflection exchanges all cells in pairs, and orientation signs are absorbed by choosing paired basis orientations. Twist the exact sequence above by the sign representation. By the preceding action computation the first kernel is H_2(X_n) as a G-module. Denote successive kernels of the sign-twisted chain by K_i.

The long exact group-homology sequences of 0->K_i->C_(i-1)^- ->K_(i-1)->0, K_0=Z^-, give
```
H_1(G,K_3) ≅ H_4(G,Z^-) ≅ Z/2.
```
The latter follows from the two-periodic resolution, with maps -2 and 0 on the sign module. In the coinvariant sequence the same group injects into H_2(X_n)_G, whose image in (C_3^-)_G is a subgroup of a free abelian group. Thus the torsion of H_2(X_n)_G is exactly Z/2; its free rank is (r_n-1)/2.

For the actual free quotient, the low-degree Cartan–Leray sequence (H_1(X_n)=0) is
```
H_3(Y_n) -> H_3(G,Z) -> H_2(X_n)_G -> H_2(Y_n) -> H_2(G,Z)=0.
```
The first arrow factors through H_3(Y_4). Indeed restriction of a labeled tournament to any four fixed vertices is complement-equivariant and maps X_n into X_4: the odd-cycle packing formula makes H monotone under induced subtournaments, and a cubical face restricts to a face. This induces a map of free covers and their classifying maps to BG. By the known X_4~S² and rational transfer, H_3(Y_4;Q)=0; Y_4 is a finite complex of dimension at most three, so its integral H_3, a subgroup of a free group of top-dimensional chains, also vanishes. Therefore H_3(Y_n)->H_3(G,Z) vanishes. Since H_3(G,Z)=Z/2, the next arrow is injective and kills precisely the unique torsion subgroup in the coinvariants. The claimed integral free group remains.

## Replay and numerical consequences

| n | cube four-faces | mod-2 rank of ∂5 | r_n | quotient H_2 rank |
|---:|---:|---:|---:|---:|
|4|1|0|1|0|
|5|10|1|9|4|
|6|60|11|49|24|
|7|280|71|209|104|
|8|1120|351|769|384|
|9|4032|1471|2561|1280|

Exact modular elimination on ternary cell addresses (0/1 fixed, 2 free) verified the entire ∂5 rank through n=9. These checks are not the proof of integral freeness: that follows from the relative integral identification and cube exactness. At n=6 the earlier Euler characteristic 30 and maximum retract dimension 3 give beta_3=1+49-30=20, so the H<=3 complex is not a mere wedge of two-spheres. Higher-degree groups beyond this case remain to be computed.

## Archive connections

- [Alexander horned sphere and tournament towers](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a394c179360d9236d6a5c457f/research/alexander_horned_sphere_tournament_commutator_towers_20261213.md): exact combinatorial invariants can coexist with very different embeddings. The H<=3 result is a specific intrinsic complex, not a claim about all sphere embeddings.
- [Information geometry of tournaments](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a394c179360d9236d6a5c457f/07-reflections/information-geometry-of-tournaments.md): connectivity of an orientation sublevel misses higher-dimensional cycles; here those cycles are explicit integral cube boundaries.
- [Permutohedral LRC geometry](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a394c179360d9236d6a5c457f/07-reflections/lrc-permutohedron-geometry-and-n14-attempt-s521o.md) and [24-cell tournaplex](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a394c179360d9236d6a5c457f/05-knowledge/results/twentyfour_cell_tournaplex_s205.out): spectator-position bits supply a cube after the braid relations have been imposed. The quotient rank 24 at n=6 is a typed homological number, not a proof that the complex is the 24-cell.

No unrestricted Chan–Pak or open topological conjecture follows; this classifies the first higher homology of the specific H<=3 chamber.
