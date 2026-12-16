# First dyadic precision that can retain the quarter-turn sign

The [odd torsion tower](https://github.com/eliottcassidy2000/math/blob/6155f95ed581e4942e8b6965cf58a37aaebe2c5e/research/beal-aliquot-cm-quarter-turn-subgroup-tower.md) cannot realize the order-eight signed aliquot lift on its rank-two translation coordinates. At 2 the opposite is true for general volume-preserving matrices, but the *first* precision and the exact shape of the bit are forced.

Fix s≥1 and write J=(0,−1;1,0). For A∈SL₂(Z/2^r) congruent to J mod 2^s, write t=tr A. Cayley–Hamilton gives
    A⁴−I=(t³−2t)A−t²I.
Consequently A⁴=I mod 2^(s+1), so one extra binary digit is never enough. At r=s+2:
* For s=1, t≡2 mod 4 gives A⁴−I=4(J−I) mod 8, and t≡0 mod 4 gives zero.
* For s≥2, A⁴−I=−2t J mod 2^(s+2), and hence is nonzero exactly when t/2^s is odd.

In the nonzero case A⁴ has order two and A has order eight. The sharp example at every s is A=(0,−1;1,2^s). Exactly half the lifts in SL₂(Z/2^(s+2)) work. To see balance, put A=J+2^s B and fix B mod 2. The first determinant condition is tr(J^(-1)B)=0 mod 2, which fixes one off-diagonal parity relation but leaves both diagonal parities free. The second determinant condition fixes one bit of the next off-diagonal digits and places no restriction on the first diagonal parities. Thus the decisive trace bit is fair among all determinant-one lifts (32 of 64), at every s.

The first new bit is not a scalar sign in these rank-two matrices: both J and J−I are nonscalar mod 2. If one insists on the Gaussian chart, meaning A commutes with J, no norm-one lift reaches order eight at the minimal precision. Indeed write A=aI+bJ; then t=2a. For s≥2 the condition a≡0 mod 2^s forces the trace bit to zero. For s=1, a is automatically even too, since A≡J mod 2, and the s=1 trace condition therefore also fails. Thus **no** Gaussian-linear determinant-one lift attains the minimal precision for any s. The example works precisely by mixing beyond the Gaussian chart. It realizes an order-eight matrix reducing to J, not a faithful elliptic automorphism or a model for the entire signed aliquot action.
