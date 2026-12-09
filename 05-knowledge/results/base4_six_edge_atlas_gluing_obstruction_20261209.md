# Glue the six directions first: a base-four atlas and a forced carry

December 9, 2026. Use the repo's [six normalized level-4 projective directions](prime_cycle_surfaces_20261207/PRIME-LINKS.md) as the concrete six-point model. Keep distinct the four underlying tournament vertices and the six sites naming its comparisons. Inherits [six-edge parity and the matching resolvent](../../01-canon/theorems/THM-2753-six-edge-parity-erasure-and-three-matching-resolvent-restoration.md), [binary-product seam bounds](quarter_traces_94_tiling_edge_seams_20261209.md), [phase-cut tower](base5_phase_cut_fractal_and_tensor_carry_20261209.md), and [AMM doubling](amm12592-doubling-structure-boxeph.md). These are local construction and obstruction results, not a claim that this realizes absolute shtukas or solves the coin problem.

## 1. Which gluing maps preserve the four vertices?

Let X_r=P¹(Z/4^r), i.e. primitive pairs up to all units. At r=1 this is the six primitive pairs mod 4 up to sign. Reduction mod 2 gives three opposite pairs. On the K4 readout, opposite means two disjoint edges. A choice of identification sends the three pairs to the three perfect matchings. The six-point graph with adjacency “not opposite” is the octahedron.

The eight triples choosing one point from each opposite pair split into four stars and four triangles of K4. Each of those families is determined once one triple is declared a star: a crossing between adjacent octahedral faces changes the color, and the dual cube is connected and bipartite. Gluing by opposition alone therefore determines two possible vertex readings, not one. Choosing the family of stars gives exactly four vertices; each of the six points belongs to exactly two stars, which recovers its two ends. The stabilizer of the star family is S4 acting on edges. For an unmarked atlas, the choice of star family itself is a two-sheet descent problem. A single marked star fixes this ambiguity on a connected chart; a marked *edge* alone does not.

Every projectivity mod 4 preserves opposition. The action on X_1 is faithful: fixing 0 and ∞ forces a diagonal matrix and fixing 1 makes it scalar. PGL_2(Z/4) has 48 elements, exactly the order of the opposition-preserving group 2³·3!. Thus all octahedral symmetries are present. Permuting whole pairs is an even permutation on six sites, while swapping one opposite pair interchanges the star and triangle families. With χ_4(1)=1, χ_4(3)=−1 and reduction bar g modulo 2,

    star-switch sign(g) = sign(g on six sites)
                        = χ_4(det g) · sign(bar g on three sites).

One proof checks elementary translation by 1, interchange of the coordinates, and diag(−1,1), which generate by row elimination over Z/4: the first acts by a four-cycle on the affine sites and switches two mod-2 slopes, the second acts by two transpositions on the six sites and one on the mod-2 slopes, the last swaps just the affine sites 1 and 3 and fixes the mod-2 slopes. Scalar changes of representative square the multiplying unit and do not change χ_4(det). Hence neither the determinant sign nor the permutation of the three pairs alone is sufficient to glue the vertex reading.

## 2. The four descendants are forced, but a constant symmetry lift is impossible

Cover X_r by the disjoint normalized coordinates (x,1) for all x mod 4^r and (1,y) for even y mod 4^r (equivalently the second chart lies over the infinite mod-2 slope). Every fiber of X_(r+1)→X_r then consists of the four choices

    x̃ + 4^r d,     d∈{0,1,2,3},

or the same formula for y, for any chosen representative x̃ of the parent. Thus the level sizes are 6·4^(r−1), and each of the original six points supports a full base-four digit tree. This is a literal gluing-compatible spacing, not an analogy to a set of six unrelated coordinates.

Given a projectivity g over Z_2, use its fractional linear expression f in the source and target normalized charts. Its denominator is a unit there. Reducing

    f(x̃+4^r d) = f(x̃) + 4^r f'(x̃)d  (mod 4^(r+1))

is valid even at r=1 since 2r≥r+1. The new digit transforms by d↦ f'(x̃)d+c_g, where c_g is the carry from f(x̃) to the chosen target representative, and f'(x̃) is odd. Products of these affine digit maps give the transition for the composite, by substitution. Changes of representatives change c_g by the corresponding source and target translations. Thus the correct gluing object is a tower of affine digit comparisons, not just one permutation per leaf address.

Here this distinction cannot be avoided by a clever choice of lifts. The star-preserving subgroup at level 4 is S4, with kernel V4 on the three opposite pairs. A nonidentity v∈V4 has order two mod 4. Any lift to mod 8 is projectively represented in the form G=I+2A, since v is trivial mod 2. The star test says det G=1 mod 4, hence tr A=0 mod 2. Cayley–Hamilton in characteristic two gives A²=(det A)I mod 2. But

    G² = I+4(A+A²) (mod 8).

This is scalar only if A is scalar mod 2, in which case v was already the identity mod 4. Therefore every lift has a nontrivial square mod 8; in particular the S4 group does not lift as a group even through this first binary half-step, and thus not through the full 4→16 step. The concrete G:x↦x+2 squares to x↦x+4, moving a fresh digit. The exact same nonsplitting applies to any subgroup of S4 meeting V4 nontrivially. Conversely a subgroup avoiding V4 injects into S3, and the sharp maximum of six *does* lift: the projectivities permuting {0,1,∞} generated by x↦1−x and x↦1/x are an actual integral S3, with star-preserving reductions. Thus the quotient can act cleanly but the complete labelled four-vertex action requires the carry.

## 3. A separate, linear normalized edge lattice

For a rank-four vertex lattice the six wedge basis vectors e_i∧e_j give an additive edge lattice. This is not automatically the projective digit tree above. The following test says when diagonal edge scaling actually comes from vertex gluing. Write r_ij for the 2-adic valuation of a nonzero marked edge scale. A diagonal vertex lift would require

    r_ij = a_i + a_j.

The three opposite sums must agree. Conversely that condition determines rational a_i uniquely: a_1=(r_12+r_13−r_23)/2 and a_j=r_1j−a_1. They are integral iff one triangle sum is even, equivalently every triangle sum is even. If edge scales are 4^r_ij instead of 2^r_ij, their valuations are even, removing precisely the parity obstruction when the opposite sums agree. For general Q_2 multipliers, require equality of the three opposite *products* and a square root of g_12 g_13/g_23. Even valuation alone is not the unit-square condition (the odd unit must be 1 mod 8). When it exists, the multiplicative vertex lift has the common ± ambiguity; if an integral, rather than rational, comparison is required, the vertex exponents must also be nonnegative. Across triple overlaps choices of such square roots must be compared rather than independently thrown away.

This is a second sense in which “powers of four” enter: they absorb the half-integral valuation obstruction of an edge-to-vertex lift. They do not absorb star/triangle reversal, the unit square class, or the actual affine motion of a new digit. Each obstruction has a different readout.

## 4. Why six comparison bits don't give four operational bits for free

For m vertices with hidden bits h_i, observing all pair comparisons h_i+h_j over F_2 gives only m−1 independent bits. The triangle equations cut out the image, and the kernel is exactly the simultaneous change of all h_i. In the K4 case the six edge comparisons have rank three. The fourth bit is *not* six more measurements; it is the bit on a marked vertex, after which every other vertex is recovered along its incident edge. Triangle consistency is the exact existence test; an anchor is the exact uniqueness test. This is the bit version of asking for a vertex reading before doing any gluing.

If h_i are the erased diagonal bits of a binary matrix, ordinary future products make the anchor operational. Over either F_2 or the Boolean OR/AND semiring, for j≠i the entry (i,j) of X E_ij is X_ii: only one summand contributes. Thus distinct choices of the hidden diagonal can always be separated by an allowed future product even though the probe output is off-diagonal. For m≥2, any continuation-exact encoding needs at least m bits and recording the diagonal attains the bound. If the pair comparisons are already retained, just one additional anchor bit is sufficient and necessary among the two possible vertex assignments. The general proof is to quotient by equality under all allowed futures, not by equality of one displayed statistic. This specializes the earlier pair-specific seam bound to arbitrary continuations and works in the literal Boolean semiring too.

## 5. What transfers to the AMM recursion, and what remains separate

[AMM 12592](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3) is an unknown-bias coin problem, not itself a statement about Boolean matrices. The earlier constructive work uses a Lucas polynomial L_R(u)=p^R+q^R (p+q=1, u=pq), a backbone, and a signed cell carry. The exact two-doubling identity at the fourfold scale is

    L_(4R) = L_R^4 − 4u^R L_R² + 2u^(2R).

It is just two applications of L_(2R)=L_R²−2u^R, so the two correction terms are forced before one chooses any search strategy. Keeping only the fourth power loses the very terms the transfer must absorb. In the block repair, division by the cell variable when the top cell vanishes carries residual information to the next row, but exact polynomial identity does not imply the next profile has capacity or satisfies parity. The new transferable test is: first verify conservation, then identify the minimal boundary state under arbitrary allowed continuations, then prove repair capacity for the forced carries. The Boolean m-bit bound gives the proof pattern, not the size of the signed AMM state.

For the absolute arithmetic construction the test is similarly concrete: label what each edge forgets; require overlap maps to preserve the normalized relations, the vertex-reading choice and the fresh digit transport; then check the genuine carry around loops. The level-4 test already rules out one tempting definition (constant vertex permutations lifted identically at all resolutions). It forces the refined comparison before any global estimates are attempted. It is not a construction of the required geometric Frobenius.
