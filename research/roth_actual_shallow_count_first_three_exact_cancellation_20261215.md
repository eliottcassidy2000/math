# Exact first-three-moment cancellation with actual odd shallow slips

The sharp nine-input moment theorem was reached concurrently ([Ramanujan](https://github.com/eliottcassidy2000/math/blob/55ba85fccd430ac764d26f21f095f0fbc520c313/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md), [peer parity bank](https://github.com/eliottcassidy2000/math/blob/c057afc1e5ee57a9f015870a0baf64c2d1e0a266/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md), [independent normalization](https://github.com/eliottcassidy2000/math/blob/52a9674fcfea81cd78c65c8af40ff26a3a9d20da/research/roth_dyadic_moments_table_free_lifting_and_nine_threshold_20261215.md)). But adding an unrestricted moment variable is not adding an actual shallow slip: the latter is odd after normalization. Here is the exact transfer.

Fix n odd normalized shallow entries of variable value 1+2z_i, and a fixed deeper tape 2v_j, all in Z₂. Write S=Σv_j and V₂=Σv_j². If the first three power sums of the whole normalized tape vanish over Z₂, then 8|n. For every n=8r≥16, the complete condition is
```
S−2V₂ ≡ 4r (mod 8).
```
In particular with no deeper tape, the positive allowed counts n≥16 are exactly the multiples of 16. At eight, the congruence is only preliminary: use the full eight-entry three-moment decoder, including its pure-parity recursion. At nine the first normalized coefficient is already odd. These claims concern the first three elementary coefficients too, by Newton over the characteristic-zero ring Z₂.

## Elimination and sufficiency

The square power sum forces 4|n. Write n=4a, define V₃=Σv_j³, and solve the first two rows for Z=Σz_i and W=Σz_i²:
```
Z = −2a−S,
W = a+S−V₂.
```
Since V₂≡S mod 2, the necessary Z≡W mod 2 says S≡a mod 2. The cubic sum is n+6Z+12W+8U+8V₃, where U=Σz_i³. Modulo four this forces Z even, hence S even and a even. Write a=2r. Solving all three rows now yields
```
Z = −4r−S,   W = 2r+S−V₂,
U = −r−3(S−2V₂)/4−V₃.
```
Integrality of U forces S−2V₂≡0 mod 4; since S,V₂ are then even, this forces S≡0 mod 4. The other two coordinates are even, and V₃≡S≡0 mod 2. Thus the remaining common-parity requirement is equivalent to the displayed congruence modulo eight. Conversely that one congruence forces S even from reduction modulo two, V₂ even by V₂≡S, and then S divisible by four. Hence it gives an integral even target triple. Because n≥16, the nine-input theorem supplies a simultaneous mixed solution for the z_i; pad by zeros, and substitute 1+2z_i. At any prescribed finite precision, truncate the inputs. No fixed finite integer tape with all three power sums exactly zero in Z is claimed.

The fourth power sum has a separate necessary read mod 16: it equals n mod 16, because odd fourth powers are 1 and even fourth powers are 0 there. Thus third-moment surjectivity does not mean fourth-moment or fourth-coefficient surjectivity. None of this changes the permitted multiplicities or the selector of the released Roth proof.
