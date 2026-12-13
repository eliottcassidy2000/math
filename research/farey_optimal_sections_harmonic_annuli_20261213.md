# The 21 optimal mod-seven sections are harmonic annuli

Euler’s [section census](https://github.com/eliottcassidy2000/abstract-structures/commit/2f871041e7c8da504b6378e4a07eb208f9b39c3c) finds exactly 21 choices of one mark over each projective line retaining the sharp 16 edges; Shannon’s [second-moment proof](https://github.com/eliottcassidy2000/abstract-structures/commit/f7e34dd7fb8a88c755a105ee43c7a3ab2f85e251) implies the sharp upper bound analytically. The additional classification is that the 21 optimal sections are in natural bijection with unordered complementary harmonic quadrilaterals on the eight anchors. Each selected complex is an eight-triangle annulus with two square boundaries.

## Proof

Use the determinant-edge cover of [the 24 projective marks](chanpak_farey_darts_projective_gluing_20261213.md). A dihedral cyclic order on four distinct anchors is harmonic here if the square multiplier is 1 modulo signs. For ordered anchors (∞,0,1,t) the multiplier is [1−t], so harmonic means t=2. There are 8·7·6/8=42 harmonic cyclic orders, since each ordered triple determines exactly one completion and each dihedral orbit has eight linear representatives. Each harmonic four-set has only one harmonic cyclic order: starting from the normalized harmonic order, the three square-multiplier classes attached to the three orders up to dihedral symmetry are [−1], [2], and [1/2], and only the first is trivial. The projective group is transitive on harmonic cycles by ordered-triple normalization.

Take the marked section, in order of indices 0,…,7:
`[[0,1],[1,0],[1,1],[1,2],[1,3],[2,1],[3,1],[2,5]]`.
The eight triangles, read by their index triples, are
`012 023 034 125 156 347 467 567`.
The determinant rule gives sixteen edges, every vertex has a four-vertex path as its link in the subcomplex, and its boundary cycles are `0164` and `2375`. These claims can be checked just by taking the displayed determinants mod 7; each boundary edge has one face and all other edges have two. The selected complex is connected, sits in the orientable mod-seven triangular map, and has Euler characteristic 8−16+8=0 and two boundary circles. It is therefore an annulus. Both projected boundaries are harmonic because they lift to closed squares. Since PGL₂(7) is transitive on harmonic cyclic orders, every harmonic four-set has a harmonic complement. The 42 cycles give precisely 21 unordered complementary pairs, with transitive PGL₂(7) action.

PGL₂(7) acts on the marked graph: rescale a representing matrix by a scalar until its determinant is ±1. The rescaling is unique modulo signs because squaring is bijective on F₇^×/{±1}. Transport the displayed section by this graph action. Its two boundaries run through all 21 complementary pairs, so there are at least 21 sections, all optimal by the 16 bound. The prior exact census gives exactly 21, so this assigns one optimal section to each pair with no triangulation ambiguity. This argument uses the census only for exhaustiveness, not for existence of the 21 configurations or the topology of any one of them.

**Scope:** this is an induced subcomplex of the Farey carrier, not the transitive flag of a p- or 7p-witness. In particular its boundary cycles do not imply anything about the order-seven quotient degrees on their H₃ or H₄.
