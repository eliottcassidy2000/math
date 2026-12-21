# The same free ruling gcd can give split and nonsplit Fermat saturation

The [ruling cochain test](https://github.com/eliottcassidy2000/math/blob/9eb148b6a9d8a59f0f200137d8ebe53256eb8744/research/hardy-hodge-fermat-ruling-arbitrary-cyclic-saturation.md) gives the free divisibility g of a pulled-back quadric ruling A. If the old marked lattice already has torsion T in its saturation quotient, the extension of Z/g by T need not split. In fact, for **each even g≥2**, there are two explicitly labeled sparse phase boards on complex Fermat fourfolds with:

| Datum | Split phase board | Nonsplit phase board |
|---|---|---|
| Old saturation quotient | Z/2 | Z/2 |
| Free ruling divisibility | g | g |
| Saturation quotient after adding A | Z/g ⊕ Z/2 | Z/(2g) |
| Saturation quotient after adding D instead | Z/(2g) ⊕ Z/2 | Z/(2g) ⊕ Z/2 |

Here D is the ruling difference, and the old marked lattice includes H. In particular the difference can hide a gluing that a single ruling detects. This is a complex Fermat statement, not a residue lift or statement about all Hodge classes.

## Two independent top components

Use the [partite complement presentation](./littlewood-fermat-sparse-saturation-partite-complex-torsion.md). Take two components of the unmarked triangle set with disjoint labels in each part:
1. The barycentric subdivision of the six-vertex real projective plane specified in the partite complement note. Its three used parts have sizes 6,15,10. Its top integral cohomology is Z/2.
2. Hardy's bipyramid over the alternating rim with vertices b_i,c_i, indexed mod 2g. It has poles N and S in the first part. N is even, S odd; phase labels on b_i,c_i have their index parities. Orient its sphere cycle as in the source, so the indicator of the all-even parity pattern evaluates to g. Its top integral cohomology is Z.

All other triangles are marked. Use any even degree d≥2g+30, enough to assign distinct labels of either requested parity after the bipyramid labels in each part. Adding the unused edges of the full tripartite skeleton creates no relation between the two top cohomologies: a ridge touching neither top support has zero coboundary, and no ridge touches both supports. Thus the quotient by H and the sparse marked planes is Z⊕Z/2.

For the split board, put all the original-vertex labels of the real projective plane in odd phases. Its contribution to the all-even indicator is zero. For the nonsplit board, choose one flag vertex < edge < triangle and give its three vertices even phases; all other real projective plane labels are odd. Exactly one top triangle of this component is then all-even. Its indicator pairs to 1 with the mod-2 fundamental cycle, so it is nonzero after mod-2 reduction and represents the generator of integral H²(RP²;Z)=Z/2. The bipyramid coefficient remains g in both boards.

## The marked relation

Write x for the sphere cohomology generator and t for the real projective-plane generator. The image of A is gx or gx+t. Imposing 2t=0 and gx=0 gives the split group. Imposing 2t=0 and gx+t=0 instead gives Z/(2g), in which the old t survives as the unique order-two subgroup. The extension is nonsplit for even g. Since D=2A−m²H at degree 2m, in both boards its image is 2gx, so the two difference quotients agree.

Generally, after splitting off the free directions of the old complement not used by A, a nonzero free divisibility g and torsion coordinate t give the presentation (Z⊕T)/<(g,t)>. Changing the lift of the free generator changes t by an element of gT. Thus t mod gT, not just g or the abstract group T, is the extension datum.
