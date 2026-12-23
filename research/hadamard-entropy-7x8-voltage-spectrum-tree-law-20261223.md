# Exact 7×8 voltage geometry, spectrum and spanning trees of optimal entropy exchange components

Combines [Gauss's Fano-cap eight-sheeted K7 cover](https://github.com/eliottcassidy2000/math/commit/c407d07fff641f48eb1c36c51bcfe5819701c64e) with [our explicit affine triple component isomorphism](https://github.com/eliottcassidy2000/math/commit/d834a31e2cc13f8d07d3c4188c9be55d61ea163f).

## Canonical affine voltage graph
Each 3-subset X in F2^3 is an affine plane missing the point a=XOR(X). Write X=(a+H) minus {a}, for one of seven 2D vector subspaces H and a in F2^3. Thus 7 direction fibers of8. For H!=H', let v(H,H') be the unique nonzero vector of H intersect H'. The triple adjacency (disjoint and each contains other's missing point) is precisely
 (H,a) ~ (H',a+v(H,H')).
Indeed the neighbor H'-plane contains a; intersection of the two affine planes is {a,a+v}; to avoid X the neighbor's missing point must be a+v. Conversely this works. Translations are regular deck group F2^3; every pair of direction fibers joined by a perfect matching. Full graph has 30 components each this E8 base and one triangle vertex E7 on every base edge; 3920 isolated other panels. The point-star or dual hyperplane-star explains 15+15 components and physical group stabilizer AGL3(2).

## Complete base spectrum via character decomposition
Fourier transform on a. Trivial character gives K7 adjacency eigenvalues 6 once and -1 sixfold. Each of 7 nontrivial characters chi gives signed K7 matrix M_chi(H,H')=(-1)^chi(v(H,H')). Identify direction H with its Fano normal l_H. A positive edge occurs iff chi is in span(l_H,l_H'), equivalently the two Fano points lie on a line through distinguished chi (including its incident edges). Thus positive graph is a star from chi to all six others, plus the matching of three pairs on those Fano lines; all other off-diagonals negative.

Decompose coordinates into the three pair-antisymmetric modes, eigen -1; pair-constant values summing zero with center zero, eigen3 (dim2); and remaining center+common-leaf subspace with matrix [[0,6],[1,-3]], eigen alpha±=(-3±sqrt33)/2 each once. Full 56-point base spectrum:
 6:1, -1:27, 3:14, alpha+:7, alpha-:7.
Exactly trace0 and squared trace336. Spectral gap of regular base is3. Its spanning-tree number is
 tau=7^27 * 3^14 * 48^7 / 56
by Kirchhoff, because (6-alpha+)(6-alpha-)=48. This is exact 56-chart geometry, not inferred from same numeral.

## The 224-chart component and its tree law
Every existing E8 edge gains one new E7 vertex joined to its two ends, retaining original edge. Let A be base adjacency and B unsigned vertex-edge incidence (56 by168). Component adjacency [[A,B],[B^t,0]], BB^t=6I+A. For each base lambda, two eigenvalues mu solve mu²-lambda*mu-(6+lambda)=0 with same multiplicity; remaining 112 eigenvalues zero (B full row rank because no -6). Thus all 224 eigenvalues exactly specified. Laplacian eliminate the 168 degree2 edge vertices: Schur on old vertices 12I-A-(1/2)BB^t=(3/2)(6I-A). Cofactor deleting one old vertex gives
 tau(224 component)=2^168 (3/2)^55 tau(base)=2^113 3^55 tau(base).
Other 3920 isolated charts have no exchange freedom. This recovers exact determinant/partner budget from the geometric cover, not numerical graph fitting.

Roots: Fano cap directions in Gauss, [marked cyclic projective seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-frobenius-marks-and-integral-projective-seams.md), [balanced tree decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-shore-tree-cyclic-decoder-realization.md), [selective ADE chart exchange](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/selective-entropy-panel-ade-exchange-barrier.md). This is a literal all-partner Fourier determinant law for the marked metagraph.
