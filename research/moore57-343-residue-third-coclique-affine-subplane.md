# Third maximum cocliques in the mass-57 equality face force an affine plane

Combine the [343-site Steiner residue and perfect-code graph](https://github.com/eliottcassidy2000/math/blob/c6c2c2616caafaeba74586f4720f2d32c73399b8/research/moore57-projective-plane-equality-343-steiner-residue.md) with Hadamard's [maximum-coclique perfect-code classification](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md). Assume the degree-57 graph exists and the mass-57 projective-plane equality case occurs. Then the two obvious maximum cocliques C0=Z union P and C1=Z union L have size400 and intersection343.

For any third maximum coclique C', there is an integer t>=7 with

    |C' intersect Z|=343-7t,
    |C' intersect B|=8t,
    |C' intersect (P union L)|=57-t.

Thus no third maximum coclique can contain more than **294** of the common 343 sites. If it contains exactly 294, the 49 excluded sites and 56 selected Steiner blocks must form an affine plane of order seven, with eight parallel classes indexed by the lines through a single plane point (or dually).

## The profile and the gap

Hoffman's equality condition for each size-400 coclique gives exactly eight neighbors in it for every outside vertex. Each B has exactly seven neighbors in Z; each z∈Z only sees B. Thus if z=|C'∩Z| and b=|C'∩B|,

    7b = 8(343-z).

Coprimality gives z=343-7t and b=8t; total size400 gives p+l=57-t for p=|C'∩P|, l=|C'∩L|. The selected B blocks form an 8-regular cover of the excluded 7t sites and use none of the retained sites. Since any two Steiner blocks meet in at most one site, their overlapping block pairs number 7t binom(8,2)=196t, which cannot exceed binom(8t,2). Thus t=0 or t>=7. For t=0 the coclique lies in Z union P union L; any size-57 independent subset in a connected regular bipartite plane incidence graph is exactly one shore (strict Hall expansion for a proper nonempty shore subset). Hence t=0 gives precisely the two original cocliques. The first possible new profile has z=294, b=56, p+l=50.

## Equality t=7: affine plane and the second marked register

The 56 selected blocks cover the 49 removed sites, each site in eight blocks. All block pairs share at most one site; equivalently all site pairs lie in at most one block. But 56 binom(7,2)=binom(49,2)=1176: each site pair is covered exactly once. This is a 2-(49,7,1) design, hence an affine plane of order7 (for any given line, the disjoint lines partition its complement, by the unique-pair property and the parameters). Its parallel classes are eight sets of seven lines.

There is also a constraint from the original projective plane. Its incidence matrix N has NN^T=7I+J. The chosen p points and l lines are pairwise nonincident by independence. Center their indicator vectors and use the singular value sqrt7 on the centered subspace:

    64 p l <= 7(57-p)(57-l),
    p l <= 7(57-p-l)=7t.

Hadamard's intersection bound for distinct maximum cocliques gives |C'∩C0|<=343 and |C'∩C1|<=343. Thus p,l<=7t. At t=7 these require p+l=50, p,l<=49, and pl<=49; the only possibilities are (1,49) and (49,1). Suppose p=1 and call the selected point P0. The 49 selected lines are exactly every line not through P0. Therefore no selected B block can have any of these line labels, nor point label P0. At each of the eight lines through P0, exactly seven selected B blocks have that line coordinate: the line is outside C', sees the selected P0, and its other seven neighbors in C' must be selected B. These groups of seven blocks are disjoint in residual support (the original line resolution), so they are the eight parallel classes of the affine plane formed on the 49 excluded sites. Likewise every other point P' in the original plane sees seven selected lines (all lines through it except P0P'), hence exactly one selected B block has that point label.

## Converse and exact next test

If the residual Steiner design has a 49-site affine subplane with 56 blocks, whose eight parallel classes correspond to the eight original lines through a fixed point P0 and whose individual blocks use each other point label exactly once, then take C' as the other 294 sites, those 56 blocks, P0 and the 49 lines not through P0. This is an independent set: its blocks never meet retained Z, have no forbidden selected endpoint label, and any two blocks either intersect in the affine subplane (one common Z neighbor, forbidding adjacency) or share their plane-line label (one common L neighbor, also forbidding adjacency). The selected projective plane points/lines are nonincident. The size is 400, so C' is maximum. Thus the t=7 possibility is equivalent to this marked affine-subplane test.

The residue therefore carries a second, exact first-hit boundary: two maximum cocliques share 343 sites, but a third must drop at least 49 of them, and equality forces a smaller affine geometry with a fully specified resolution. This is conditional on the mass-57 face, not a proof that the 57 graph or that face exists. It offers a concrete finite comparison to search in candidate designs, preserving the marked line and point labels instead of just an unlabelled Steiner subplane.
