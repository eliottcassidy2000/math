# Two ordinary automorphism rungs of the 248-contact checkerboard

Starting point: [Hardy's 248-contact parity-twisted lattice](https://github.com/eliottcassidy2000/math/blob/2d171995254b41f1b5ae7da2f5a009ccd578c9ac/research/hardy-eight-dimensional-checkerboard-code-parity-twist-248-contacts.md). Compare [the separate six-dimensional tower](https://github.com/eliottcassidy2000/math/blob/7fec23374074c4a13aab364930e64396e172b926/research/hadamard-cross-polytope-deep-hole-five-rung-tower.md). These are ordinary automorphisms of finite metric stabilizers, not lattice-coordinate symmetries after rung zero.

Let U be the natural two-dimensional binary module for S3=GL(U), E the even-weight module in the four-coordinate permutation representation of S4, and D its two-dimensional quotient by constants. There are three exact orders:

    G0: 1536
    G1: 36864
    G2: 73728

The center is C2² at G0 and trivial at G1 and G2. Neither G0 nor G1 is complete. No claim of completeness is made at G2.

## Rung zero

Write a coordinate of the eight-name cube as (t,y), with the marked direction along t and y in the binary affine plane. Signed symmetries have two independent affine functions of y: the sign mask, and the t-translation. The induced affine permutation on y is S4. Thus G0=(E⊗U):S4, where U here only names the two copies. Its center consists exactly of the two constant functions.

To make this decomposition intrinsic, let P=O2(G0). Its center is Z=U, and P/Z has coordinates (M,y) with M a map from the binary plane of translations to U. Squaring is q(M,y)=My. The shore y=0 is the unique four-dimensional totally singular subspace: if its projection to y has rank r>0, the matrix part of the kernel annihilates that projection, by polarization of q. Thus dimension is at most r+2(2-r)≤3. This makes A=E⊗U characteristic, including its two central bits.

## First rung

Every induced automorphism of G0/A=S4 is inner. Automorphisms over the identity are module automorphisms and cocycles. The module endomorphism ring of E is F2: translations fix constants, the quotient D is irreducible for GL2(2), and translation action ties the scalars on the two layers. A putative remaining map D→constants is zero by GL2(2)-equivariance. Hence the module automorphisms of A are GL(U).

Under conjugation by S4, Z¹(S4,E)=E*⊕F2. For the E* part take the map from all four-coordinate functions to cocycles by taking coboundaries; these land in E and the kernel is constants. The additional line is the constant function times the sign character. It is outside the first part: evaluate at a fixed coordinate of a transposition. For dimension, the exact sequence even-weight → permutation module → trivial gives dim H¹(S4,E)=2: H⁰ of the permutation module maps to zero, while the one-dimensional H¹ of the permutation module (by induction from S3) maps to zero on H¹ of the trivial module. The last zero can be read on a transposition: its two fixed coordinates contribute 1 each to the transfer and its two-cycle contributes zero. With the two-dimensional coboundary subspace, this gives four dimensions in Z¹. Alternatively the exact replay below checks that dimension without induction or cohomology.

Consequently G1=((E*⊕F2)⊗U):(S4×S3). Its center is trivial because the quotient is centerless and the new S3 has no fixed vector on the module.

## Second rung

Let A1=(E*⊕F2)⊗U, P1=O2(G1), and Y=O2(S4). As an S4-module, E* has a two-dimensional submodule D and a one-dimensional top. On the top, a translation y sends the lift to the lift plus an element of D; this identifies Y with D. This follows also by dualizing the affine functions, where y adds evaluation of the slope at y to the constant term.

The center of P1 is W=(D⊗U)⊕U. Modulo W, squaring on U⊕Y is q(s,y)=y⊗s. There are exactly two maximal totally singular subspaces, the two shores. They are intrinsically distinguished: P1-quotient S3×S3 acts on W, and the two factors have fixed-space dimensions 2 and 0 respectively. Both shores are therefore characteristic as subspaces for automorphisms of G1; the preimage of the U shore is A1.

S4×S3 has only inner automorphisms: its characteristic normal C3 in the second factor has centralizer with derived subgroup A4, and the centralizer of that A4 is the second factor. The first factor is then its centralizer. Over the identity on this quotient the module automorphisms of A1 have order two. Indeed End(E*) is scalar, Hom(E*,F2) is the top projection, and Hom(F2,E*) vanishes. The only nonidentity unit adds the top to the trivial summand, leaving both other layers unchanged. For the cocycles, the normal C3 in the second factor acts fixed-point freely on A1. Restriction of any cocycle to it is a coboundary (average over C3); subtract that coboundary and the cocycle then takes values fixed by C3, hence is zero. Thus Z¹ has 2^8 elements, and Aut(G1) is G1 extended by the single top-to-trivial shear of order two. This semidirect extension is also centerless, since the new shear commutes with both quotient factors but is not an inner automorphism of G1.

## Exact finite replay of the first cocycle count

Enumerate the eight even four-bit masks for each of c((01)) and c((0123)). Propagate from the identity on the right Cayley edges by c(gh)=c(g)+g c(h), rejecting any inconsistent assignment. The 16 accepted ordered pairs in bitmask notation are:

    [[0,0],[0,5],[0,9],[0,12],[3,3],[3,6],[3,10],[3,15],[12,0],[12,5],[12,9],[12,12],[15,3],[15,6],[15,10],[15,15]]

These counts concern the marked 248-contact checkerboard, not all 8D lattices. The two shores are distinguished by the same physical mark that made the additional quarter-grid contacts possible.
