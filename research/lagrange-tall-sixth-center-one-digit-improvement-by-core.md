# The characteristic core saves one digit in the tall sixth center

For the minimal-field rotating perfect-core family with p≥5, s=e−1≥2 and T≥3s, the sixth ordinary automorphism group has a central cyclic subgroup of exact order

```
p^(T−3s+1).
```

In particular at T=3s the sixth center is already nontrivial. This improves [the unrestricted inverse-seam estimate](https://github.com/eliottcassidy2000/math/blob/082086b8b919e3ccaa34b4f5a845b3900ed19b82/research/euler-tall-general-sixth-center-inverse-seam.md) by one p-digit using an actual group invariant. It does not identify the whole center.

## The long formal shears from J do not lift

Write H=Aut⁵G=J×B, where B is the old AGL₂(Z/p^s) companion times the residual fifth carry. By [the integral fifth seam](https://github.com/eliottcassidy2000/math/blob/0a862340ef8f30046ef53ab257c67ca806353a85/research/automorphism-tower-perfect-rotation-fifth-full-seam.md), the only length-s short abelianization rails of H are the two from J. Its perfect core I is a product of the original large simple type, absent from the other factors (their only nonabelian simple type is PSL₂(F_p)). Consequently I is characteristic: an automorphic image projects to a perfect normal subgroup in B that would need the same simple type, and its projection to J lies in I because J/I is solvable. Thus B=C_H(I) is characteristic, using C_J(I)=1. For any automorphism of H the B-component of the image of J centralizes B, so it lies in Z(B).

This is the promised group-level obstruction to [the formal shear](https://github.com/eliottcassidy2000/math/blob/8b7e4dccc166387fe4a07c0d9c6b4a1b0e7cb664/research/lagrange-tall-sixth-inverse-seam-formal-optimality.md): a lifting shear from J into the abelianization of B can only land in the image of its center, not an arbitrary long target digit.

## Invert the interface on the characteristic complement

Write Z=Z(B)=Z(H), A_B=(B_ab)_p and i_B:Z→A_B. Put L=T−2s. Removing the two J rails, every short factor of A_B has exponent dividing p^(s−1), and the lone length-L rail is read on Z by multiplication by p^(s−1). Thus

```
p^(s−1) A_B ⊂ i_B(Z),   p^(s−1) ker(i_B)=0.
```

Define h_B by lifting p^(s−1)x through i_B and multiplying the lift by p^(s−1). It is canonical on B and h_B i_B=p^(2s−2) on Z, with image p^(s−1) times the long center, of order p^(L−s+1). Extend h_B to the p-abelianization of H by zero on J. This extension still intertwines **every actual** automorphism of H: its restriction on B is natural, and the only possible B-component transported from J lies in Z, where its p-primary image has exponent at most p^s. On this image h_B i_B=p^(2s−2) vanishes since 2s−2≥s. Hence the choice of J complement does not spoil equivariance.

The correction g↦g h_B([g]_B) is therefore central in Aut(H). It is invertible since it acts on Z by the unit 1+p^(2s−2) and fixes H/Z. Its n-th power multiplies the additive correction by the corresponding geometric sum, whose p-adic valuation for odd p is v_p(n). Its exact order is p^(L−s+1), as stated.

The two separated readings matter concretely: the whole center diagram permits a fictional length-s cross shear, whereas the characteristic perfect core restricts actual cross maps to the old center. This is a real difference in the next ordinary group, not a change of cyclic generator or an external reset.
