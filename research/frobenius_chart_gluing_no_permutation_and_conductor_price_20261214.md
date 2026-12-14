# A chart permutation cannot repair an integral Frobenius gluing

Start from [the sign chart obstruction](https://github.com/eliottcassidy2000/math/blob/8e879402817bc72987ad608af580a9c34adc28fc/research/one_seam_sharp_signed_height_and_frobenius_gluing_gate_20261214.md), the atlas's [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md), and the distinction between a [physical converse on paths](https://github.com/eliottcassidy2000/math/blob/4613a684c2342c2effa5a2056928b0989bd567e5/research/frobenius_bank_swap_physical_self_converse_tournament_20261214.md) and Frobenius on their common scalar ring.

Let A=W(F_(2^e)), with fraction field K and unramified Frobenius φ. Let R⊂A^r be any full finite A-order (containing diagonal A), so its generic fiber is K^r. A Frobenius lift means a unital endomorphism F of R restricting to φ on diagonal A and satisfying F(x)=x² modulo 2R.

## Fixed-ring rigidity, including permutations

**If the generic-fiber action of F is bijective, then R=A^r and F acts coordinatewise with no permutation.** Over K any bijective φ-semilinear ring endomorphism of K^r permutes the primitive coordinate idempotents and acts as φ on each coefficient. A positive power of F is therefore the identity: take a multiple of e and of the permutation order. On R/2R the same power is a positive iterate of squaring, hence there are no nonzero nilpotents.

The reduction map R/2R→(A/2A)^r now has zero kernel. Indeed fullness gives some c with 2^c A^r⊂R. For any x in its kernel representative x∈2A^r, we have x^(c+1)∈2^(c+1)A^r⊂2R, so the residue of x is nilpotent and must vanish. Both sides have dimension r over A/2A because R is a full free A-lattice. The reduction is thus an isomorphism. In particular A^r=R+2A^r, and Nakayama on the finite module A^r/R gives R=A^r. Squaring fixes each coordinate idempotent modulo 2; a nonidentity permutation cannot do so in the product. This argument applies to arbitrary full gluing orders, not only coordinatewise conductor congruences.

## Exact price along a varying family

For m≥0 write R_m for the tuples whose coordinates are all congruent modulo 2^m. Let r≥2. For a map R_m→R_n with m≥n, compare its reduction to x↦x² using the natural inclusion R_m⊂R_n as reference. The chartwise coefficientwise φ map always exists. It gives this relative Frobenius comparison **if and only if m≥n+1, or m=n=0**.

To check, use coordinates (a,a+2^m b_1,…,a+2^m b_(r−1)) and the basis of diagonal 1 together with D_i^(m)=2^m e_i. For m≥1 the non-diagonal basis vectors square to zero modulo 2 in the source. Their images in the target are 2^(m−n)D_i^(n). If m>n these are zero modulo 2 in the target; if m=n≥1 they are nonzero, whereas their squares vanish. On coefficients the required comparison is exactly φ modulo 2. At m=n=0 the product is split and φ already works. Thus every one-step relative Frobenius comparison within this tower must lower the gluing exponent by at least one until the product is reached. This is a loss of integral congruence thickness, not a failure in the split chart values.

The example with two signs is R_1 for r=2. The theorem also explains why a genuine physical swap or odd rotation of a marked bank cannot, by itself, repair gluing on a fixed finite full order. Such actions still matter for covariant markings and may be legitimate in other comparison categories. The result says nothing about Frobenius lifts on a nonbijective generic map beyond this criterion, nor about a global absolute shtuka.
